#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os,sys,copy
import numpy as np
from numpy import linalg
import functools
import argparse
import random
from collections import defaultdict, deque
import htkmfc
from multiprocessing import Pool, cpu_count

VERBOSE = False
epsilon_log = 1E-80

class Phone:
    def __init__(self, phn_id, phn):
        self.phn_id = phn_id
        self.phn = phn
        self.to_ind = []
    def update(self, indice):
        self.to_ind.append(indice)
    def __repr__(self):
        return self.phn + ": " + str(self.phn_id) + str(self.to_ind) + '\n'

def clean(s):
    return s.strip().rstrip('\n')

def perform_snowball_sampling(linear_trans_mat, gmms_, old_map, target_K):
    N = linear_trans_mat.shape[0]
    if target_K is None or target_K >= N:
        return linear_trans_mat, gmms_, old_map

    print(f"Snowball: Sampling N={N} -> K={target_K}...")
    
    # 1. 初始集合
    selected_indices = {0} # 从起始状态开始
    all_indices = set(range(N))
    current_node = 0
    
    # 为了防止死循环，设置一个尝试计数器
    attempts = 0
    max_attempts = target_K * 10 

    while len(selected_indices) < target_K and attempts < max_attempts:
        attempts += 1
        
        # 寻找当前节点所有的有效后续状态（概率 > 0）
        probs = linear_trans_mat[current_node, :]
        # 找到所有未被选中的邻居
        neighbors = np.where(probs > 0)[0]
        unselected_neighbors = [n for n in neighbors if n not in selected_indices]
        
        if unselected_neighbors:
            # 优先从没选过的邻居里选一个
            next_node = random.choice(unselected_neighbors)
            selected_indices.add(next_node)
            current_node = next_node
        else:
            # 【关键改进】如果没有未选邻居，不再只随机挑已有的，而是强制从全局中找一个
            # 这种策略能打破“局部闭环”
            remaining = list(all_indices - selected_indices)
            if not remaining: break
            
            # 寻找与当前集合有连接的外部节点（扩张边缘）
            # 或者直接随机选一个新起点开始新一轮路径游走
            next_node = random.choice(remaining)
            selected_indices.add(next_node)
            current_node = next_node

    # 2. 如果采样数量仍然不足（通常不会发生），补齐到 target_K
    if len(selected_indices) < target_K:
        remaining = list(all_indices - selected_indices)
        needed = target_K - len(selected_indices)
        selected_indices.update(random.sample(remaining, min(needed, len(remaining))))

    sorted_indices = sorted(list(selected_indices))
    print(f"Snowball: Final sampling count: {len(sorted_indices)}")

    # 3. 矩阵重构与归一化
    new_matrix = linear_trans_mat[np.ix_(sorted_indices, sorted_indices)]
    
    # 修复稀疏断路问题：确保每一行至少有一个去向
    for i in range(new_matrix.shape[0]):
        row_sum = new_matrix[i, :].sum()
        if row_sum > 0:
            new_matrix[i, :] /= row_sum # 重新归一化
        else:
            # 如果断路，连接到逻辑上的下一个状态，维持链式拓扑
            if i + 1 < new_matrix.shape[0]:
                new_matrix[i, i+1] = 1.0
            else:
                new_matrix[i, i] = 1.0 # 最后一个状态自环
                
    new_gmms = [gmms_[i] for i in sorted_indices]
    new_map = {new_idx: old_map[old_idx] for new_idx, old_idx in enumerate(sorted_indices)}
    
    return new_matrix, new_gmms, new_map

def precompute_det_inv(gmms, transitions_dict):
    ret = []
    sorted_phones = sorted(transitions_dict.items(), key=lambda item: item[1].phn_id)
    for phn, _ in sorted_phones:
        gm = gmms[phn]
        for gm_st in gm:
            pi_k = []
            mu_k = []
            inv_sqrt_det_sigma = []
            inv_sigma = []
            for component in gm_st:
                pi_k.append(component[0])
                mu_k.append(component[1])
                sigma2_k = component[2]
                inv_sqrt_det_sigma.append(1.0 / np.sqrt(linalg.det(2 * np.pi * np.diag(sigma2_k))))
                inv_sigma.append(1.0 / np.array(sigma2_k))
            ret.append((np.array(pi_k) * np.array(inv_sqrt_det_sigma),
                    np.array(mu_k).T,
                    np.array(inv_sigma).T))
    return ret

def compute_likelihoods(gmms_, mat):
    # 计算 B 矩阵 (Log Emissions)
    ret = np.ndarray((mat.shape[0], len(gmms_)), dtype="float64")
    ret[:] = 0.0
    for state_id, mixture in enumerate(gmms_):
        pis, mus, inv_sigmas = mixture
        x_minus_mus = np.ndarray((mat.shape[0], mus.shape[0], mus.shape[1]))
        x_minus_mus.T[:,] = mat.T
        x_minus_mus -= mus
        x_minus_mus = x_minus_mus ** 2
        x_minus_mus *= inv_sigmas
        components = np.exp(-0.5 * x_minus_mus.sum(axis=1))
        dot_prod = np.dot(components, pis)
        ret[:, state_id] = dot_prod
    return ret

def phones_mapping(gmms, transitions_dict):
    map_states_to_phones = {}
    i = 0
    sorted_phones = sorted(transitions_dict.items(), key=lambda item: item[1].phn_id)
    for phn, _ in sorted_phones:
        gm = gmms[phn]
        st_id = 2
        for gm_st in gm:
            map_states_to_phones[i] = phn + "[" + str(st_id) + "]"
            i += 1
            st_id += 1
    return map_states_to_phones

def parse_hmm(f):
    l = f.readlines()
    n_phones = 0
    n_states_tot = 0
    numstate = 0
    for line in l:
        if '~h' in line: n_phones += 1
        elif '<NUMSTATES>' in line:
            numstate = max(numstate,int(line.strip().split()[1]) - 2)
            n_states_tot += int(line.strip().split()[1]) - 2
    transitions = ({}, np.ndarray((n_states_tot, n_states_tot), dtype='float64'))
    TRAN = {}
    STAT = {}
    gmms = {}
    phn = ""
    tp = ""
    sp = ""
    phn_id = -1
    current_states_numbers = 0
    inhmm = False
    for i, line in enumerate(l):
        if '<BEGINHMM>' in line:
            inhmm = True
        elif '~t' in line:
            tp = clean(line).split()[1].strip('"')
            if inhmm:
                n_st = len(TRAN[tp])
                transitions[0][phn] = Phone(phn_id, phn)
                for j in range(n_st):
                    transitions[0][phn].update(current_states_numbers + j)
                    transitions[1][current_states_numbers + j] = \
                        [0.0 for tmp_k in range(current_states_numbers)] + \
                        TRAN[tp][j] + \
                        [0.0 for tmp_k in range(n_states_tot - current_states_numbers - n_st)]
                current_states_numbers += n_st
        elif '<TRANSP>' in line:
            n_st = int(clean(line).split()[1]) - 2
            matrix_block = []
            for j in range(n_st):
                matrix_block.append(list(map(float, clean(l[i + j + 2]).split()[1:-1])))
            TRAN[tp] = matrix_block
        elif '~s' in line:
            sp = clean(line).split()[1].strip('"')
            if not inhmm:
                STAT[sp] = []
            else:
                gmms[phn].append(copy.deepcopy(STAT[sp]))
        elif '<MIXTURE>' in line: STAT[sp].append([float(clean(line).split()[2])])
        elif '<MEAN>' in line or '<VARIANCE>' in line:
            if not len(STAT[sp]): STAT[sp].append([1.0])
            STAT[sp][-1].append(np.array(list(map(float, clean(l[i+1]).split())), dtype='float64'))
        elif '~h' in line:
            phn = clean(line).split()[1].strip('"')
            phn_id += 1
            gmms[phn] = []

    return n_states_tot, transitions, gmms

def initialize_transitions(trans):
    # 简化版初始化，仅做平滑
    for phn1, phone1 in trans[0].items():
        if phn1 == '!EXIT':
            trans[1][phone1.to_ind[-1]][:] = 0.0
            trans[1][phone1.to_ind[-1]][phone1.to_ind[-1]] = 1.0
            continue
        already_in_prob = trans[1][phone1.to_ind[-1]][phone1.to_ind[-1]]
        to_distribute = (1.0 - already_in_prob)
        value = to_distribute / (len(trans[0]) - 1)
        for phn2, phone2 in trans[0].items():
            if phn2 == '!ENTER':
                trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = 0.0
                continue
            trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = value
        trans[1][phone1.to_ind[-1]] /= trans[1][phone1.to_ind[-1]].sum(0)
    return trans

def penalty_scale_linear(trans, insertion_penalty_linear=1.0, scale_factor=1.0):
    """
    保持在线性空间处理转移概率。
    insertion_penalty_linear: 线性空间的惩罚项（如果是惩罚，值应 < 1.0，例如 0.5）
    """
    # 直接使用原始矩阵
    linear_trans = trans[1].copy() 
    
    for phn1, phone1 in trans[0].items():
        for phn2, phone2 in trans[0].items():
            # 在线性空间，scale_factor 变成幂运算，penalty 变成乘法
            # P_new = (P_old ^ scale_factor) * penalty
            prob = linear_trans[phone1.to_ind[-1]][phone2.to_ind[0]]
            linear_trans[phone1.to_ind[-1]][phone2.to_ind[0]] = (prob ** scale_factor) * insertion_penalty_linear
            
    return (trans[0], linear_trans)

class ExportLoop(object):
    def __init__(self, comp_likelihoods, output_dir):
        self.comp_likelihoods = comp_likelihoods
        self.output_dir = output_dir

    def __call__(self, line):
        cline = clean(line)

        path_parts = cline.strip().split(os.sep)
        if len(path_parts) >= 3:
            last_three = path_parts[-3:]
            last_three[-1] = os.path.splitext(last_three[-1])[0]
            base_name = "_".join(last_three)
        else:
            base_name = os.path.splitext(os.path.basename(cline))[0]

        if not os.path.exists(cline):
            if cline.startswith("./"):
                alternative_path = cline.replace("./", "./FLASH/", 1)
            else:
                alternative_path = os.path.join("./FLASH", cline)
        
            if os.path.exists(alternative_path):
                cline = alternative_path
            else:
                print(f"Error: File not found: {cline} or {alternative_path}")

        try:
            # 1. 读取 Observation (O)
            htk_reader = htkmfc.HTKFeat_read(cline)
            observation = htk_reader.getall() # (T, D)

            
            # 2. 计算 Emission Probability (B)
            b_matrix = self.comp_likelihoods(observation)
            
            # 3. 保存为 TXT
            # header 可以帮助识别列数或数据含义
            # obs_path = os.path.join(self.output_dir, f"{base_name}_Obser.txt")
            b_path = os.path.join(self.output_dir, f"{base_name}_B.txt")
            # 使用 savetxt
            # np.savetxt(obs_path, observation, fmt='%.6f', delimiter='\t')
            np.savetxt(b_path, b_matrix, delimiter='\t')

            print(f"{base_name} shap[0]: {b_matrix.shape[0]} shape[1] {b_matrix.shape[1]}")
            
            return f"Processed: {base_name} (T={observation.shape[0]})"
        except Exception as e:
            return f"Error processing {base_name}: {str(e)}"

def process_export(output_dir, iscpfname, ihmmfname, target_K=None):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    print(">>> 1. Parsing HMM...")
    with open(ihmmfname) as ihmmf:
        n_states, transitions, gmms = parse_hmm(ihmmf)

    print(">>> 2. Precomputing GMMs...")
    gmms_ = precompute_det_inv(gmms, transitions[0])
    map_states_to_phones = phones_mapping(gmms, transitions[0])

    print(">>> 3. Initializing Transitions (Flat/Uniform for simplicity)...")
    # 如果原脚本有复杂的 LM 加载，这里为了纯粹导出矩阵，默认使用均匀分布或简单初始化
    # 如果需要 LM 影响 A 矩阵，请将原脚本的 LM 解析代码复制回来
    transitions = initialize_transitions(transitions)

    print(">>> 4. Creating Log Transition Matrix (A)...")
    _, full_log_matrix = penalty_scale_linear(transitions, insertion_penalty_linear=1.0, scale_factor=1.0)

    reduced_matrix, reduced_gmms, reduced_map = perform_snowball_sampling(
        full_log_matrix, gmms_, map_states_to_phones, target_K
    )
    
    n_states_reduced = reduced_matrix.shape[0]
    pi_vector = np.ones(n_states_reduced, dtype=np.float64) * -1e10 # Log 0
    
    start_found = False
    for idx, name in reduced_map.items():
        # 典型的 HTK 起始状态命名
        if 'ENTER' in name or 'h#[2]' in name:
            pi_vector[idx] = 0.0 # Log 1
            start_found = True
            print(f"Found Start State: Index {idx} ({name})")
    
    if not start_found:
        print("Warning: Start state (!ENTER/h#) not found in sampled graph. Using uniform Pi.")
        pi_vector[:] = np.log(1.0 / n_states_reduced)

    # 导出全局矩阵 A 和 Pi
    np.savetxt(os.path.join(output_dir, "A.txt"), reduced_matrix, delimiter='\t')
    
    pi_prob_vector = np.exp(pi_vector)
    if pi_prob_vector.sum() > 0:
        pi_prob_vector /= pi_prob_vector.sum()
    # Pi 向量保存为单行或单列
    np.savetxt(os.path.join(output_dir, "Pi.txt"), pi_prob_vector)
    
    # 导出映射表（保持原样，已经是txt）
    with open(os.path.join(output_dir, "state_map.txt"), "w") as f:
        for k, v in reduced_map.items():
            f.write(f"{k} {v}\n")

    print(f">>> Saved A.txt shape: {reduced_matrix.shape}")
    print(f">>> Saved Pi.txt shape: {pi_vector.shape}")

    print(">>> 7. Computing B for all files in SCP...")
    likelihoods_computer = functools.partial(compute_likelihoods, reduced_gmms)
    
    exporter = ExportLoop(likelihoods_computer, output_dir)
    
    with open(iscpfname, encoding='utf-8') as iscpf:
        files = [line.strip() for line in iscpf if line.strip()]
    # 并行处理
    p = Pool(cpu_count())
    results = p.map(exporter, files)
    p.close()
    p.join()

    print(">>> Done.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export HMM Matrices (A, B, Pi, O) to NumPy format.")
    
    parser.add_argument('output_dir', help='Directory to save .npy files.')
    parser.add_argument('input_scp_fname', help='Path to the input SCP file list.')
    parser.add_argument('input_hmm_fname', help='Path to the HMMdefs file.')
    parser.add_argument('--K', type=int, default=None, dest='target_K',
                        help='Target state space size for Snowball Sampling.')

    args = parser.parse_args([
        './FLASH/src/input/real',
        './FLASH/data/test/test.scp',
        './FLASH/src/generator/hmmdefs_tri',
        '--K', '1024'
    ])
    
    process_export(args.output_dir, args.input_scp_fname, args.input_hmm_fname, target_K=args.target_K)