#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os,sys,copy,json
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


def json_numpy_default(value):
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(f"Object of type {value.__class__.__name__} is not JSON serializable")


def matrix_stats(matrix):
    edge_count = int(np.count_nonzero(matrix > 0))
    n_states = int(matrix.shape[0])
    density = edge_count / float(n_states * n_states) if n_states else 0.0
    avg_out_degree = edge_count / float(n_states) if n_states else 0.0
    dead_rows = int(np.sum(matrix.sum(axis=1) <= 0))
    return {
        "states": n_states,
        "edge_count": edge_count,
        "density": density,
        "avg_out_degree": avg_out_degree,
        "dead_rows": dead_rows,
    }

def repair_and_normalize_sampled_matrix(new_matrix, original_matrix, sorted_indices):
    """Normalize a sampled subgraph and repair rows that lost all outgoing edges."""
    index_lookup = {old_idx: new_idx for new_idx, old_idx in enumerate(sorted_indices)}
    dead_row_repairs = 0
    self_loop_repairs = 0

    for i, old_idx in enumerate(sorted_indices):
        row_sum = new_matrix[i, :].sum()
        if row_sum > 0:
            new_matrix[i, :] /= row_sum
            continue

        dead_row_repairs += 1
        original_neighbors = np.where(original_matrix[old_idx, :] > 0)[0]
        selected_neighbors = [n for n in original_neighbors if n in index_lookup]

        if selected_neighbors:
            best_old_neighbor = max(
                selected_neighbors,
                key=lambda n: original_matrix[old_idx, n],
            )
            new_matrix[i, index_lookup[best_old_neighbor]] = 1.0
        else:
            new_matrix[i, i] = 1.0
            self_loop_repairs += 1

    return {
        "dead_row_repairs": dead_row_repairs,
        "self_loop_repairs": self_loop_repairs,
    }

def build_sampling_metadata(sample_mode, seed, original_matrix, sampled_matrix,
                            target_K, sorted_indices, repair_stats,
                            extra=None):
    before = matrix_stats(original_matrix)
    after = matrix_stats(sampled_matrix)
    metadata = {
        "sample_mode": sample_mode,
        "seed": seed,
        "original_states": before["states"],
        "target_K": target_K,
        "actual_K": after["states"],
        "edge_count_before": before["edge_count"],
        "edge_count_after": after["edge_count"],
        "density_before": before["density"],
        "density_after": after["density"],
        "avg_out_degree_before": before["avg_out_degree"],
        "avg_out_degree_after": after["avg_out_degree"],
        "dead_rows_before": before["dead_rows"],
        "dead_rows_after": after["dead_rows"],
        "dead_row_repairs": repair_stats.get("dead_row_repairs", 0),
        "self_loop_repairs": repair_stats.get("self_loop_repairs", 0),
        "selected_indices_preview": sorted_indices[:20],
    }
    if extra:
        metadata.update(extra)
    return metadata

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

def perform_snowball_sampling(linear_trans_mat, gmms_, old_map, target_K, seed=None):
    N = linear_trans_mat.shape[0]
    rng = random.Random(seed)
    if target_K is None or target_K >= N:
        sorted_indices = list(range(N))
        metadata = build_sampling_metadata(
            "snowball", seed, linear_trans_mat, linear_trans_mat,
            target_K, sorted_indices, {"dead_row_repairs": 0, "self_loop_repairs": 0},
            extra={"sampling_attempts": 0, "fallback_random_fill": 0},
        )
        return linear_trans_mat, gmms_, old_map, metadata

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
            next_node = rng.choice(unselected_neighbors)
            selected_indices.add(next_node)
            current_node = next_node
        else:
            # 【关键改进】如果没有未选邻居，不再只随机挑已有的，而是强制从全局中找一个
            # 这种策略能打破“局部闭环”
            remaining = list(all_indices - selected_indices)
            if not remaining: break
            
            # 寻找与当前集合有连接的外部节点（扩张边缘）
            # 或者直接随机选一个新起点开始新一轮路径游走
            next_node = rng.choice(remaining)
            selected_indices.add(next_node)
            current_node = next_node

    # 2. 如果采样数量仍然不足（通常不会发生），补齐到 target_K
    if len(selected_indices) < target_K:
        remaining = list(all_indices - selected_indices)
        needed = target_K - len(selected_indices)
        selected_indices.update(rng.sample(remaining, min(needed, len(remaining))))

    sorted_indices = sorted(list(selected_indices))
    print(f"Snowball: Final sampling count: {len(sorted_indices)}")

    # 3. 矩阵重构与归一化
    new_matrix = linear_trans_mat[np.ix_(sorted_indices, sorted_indices)]
    repair_stats = repair_and_normalize_sampled_matrix(new_matrix, linear_trans_mat, sorted_indices)
                
    new_gmms = [gmms_[i] for i in sorted_indices]
    new_map = {new_idx: old_map[old_idx] for new_idx, old_idx in enumerate(sorted_indices)}
    metadata = build_sampling_metadata(
        "snowball", seed, linear_trans_mat, new_matrix, target_K,
        sorted_indices, repair_stats,
        extra={"sampling_attempts": attempts, "fallback_random_fill": max(0, target_K - len(sorted_indices))},
    )
    
    return new_matrix, new_gmms, new_map, metadata


def find_preferred_start_state(old_map):
    priorities = ("ENTER", "H#", "SIL", "SP")
    for keyword in priorities:
        for idx, name in sorted(old_map.items()):
            if keyword in name.upper():
                return idx
    return 0

def weighted_choice(candidates, rng):
    total = sum(weight for _, weight in candidates)
    if total <= 0:
        return rng.choice([node for node, _ in candidates])

    threshold = rng.random() * total
    acc = 0.0
    for node, weight in candidates:
        acc += weight
        if acc >= threshold:
            return node
    return candidates[-1][0]

def perform_connected_sampling(linear_trans_mat, gmms_, old_map, target_K, seed=None, top_m=8):
    N = linear_trans_mat.shape[0]
    rng = random.Random(seed)
    if target_K is None or target_K >= N:
        sorted_indices = list(range(N))
        metadata = build_sampling_metadata(
            "connected", seed, linear_trans_mat, linear_trans_mat,
            target_K, sorted_indices, {"dead_row_repairs": 0, "self_loop_repairs": 0},
            extra={"start_state": find_preferred_start_state(old_map), "connected_fallback_count": 0,
                   "disconnected_fill_count": 0, "top_m": top_m},
        )
        return linear_trans_mat, gmms_, old_map, metadata

    print(f"Connected: Sampling N={N} -> K={target_K} with seed={seed}...")
    start_state = find_preferred_start_state(old_map)
    selected = {start_state}
    frontier = {}
    connected_fallback_count = 0
    disconnected_fill_count = 0

    def add_frontier_from(state):
        neighbors = np.where(linear_trans_mat[state, :] > 0)[0]
        for neighbor in neighbors:
            if neighbor in selected:
                continue
            weight = float(linear_trans_mat[state, neighbor])
            frontier[neighbor] = max(frontier.get(neighbor, 0.0), weight)

    add_frontier_from(start_state)

    while len(selected) < target_K:
        candidates = [(node, weight) for node, weight in frontier.items() if node not in selected]

        if not candidates:
            connected_fallback_count += 1
            selected_list = list(selected)
            candidates = []
            for node in sorted(set(range(N)) - selected):
                in_weight = float(linear_trans_mat[selected_list, node].max()) if selected_list else 0.0
                out_weight = float(linear_trans_mat[node, selected_list].max()) if selected_list else 0.0
                weight = max(in_weight, out_weight)
                if weight > 0:
                    candidates.append((node, weight))

        if not candidates:
            remaining = sorted(set(range(N)) - selected)
            needed = target_K - len(selected)
            fill_count = min(needed, len(remaining))
            selected.update(rng.sample(remaining, fill_count))
            disconnected_fill_count += fill_count
            break

        candidates.sort(key=lambda item: item[1], reverse=True)
        chosen = weighted_choice(candidates[:top_m], rng)
        selected.add(chosen)
        frontier.pop(chosen, None)
        add_frontier_from(chosen)

    sorted_indices = sorted(selected)
    print(f"Connected: Final sampling count: {len(sorted_indices)}")

    new_matrix = linear_trans_mat[np.ix_(sorted_indices, sorted_indices)]
    repair_stats = repair_and_normalize_sampled_matrix(new_matrix, linear_trans_mat, sorted_indices)
    new_gmms = [gmms_[i] for i in sorted_indices]
    new_map = {new_idx: old_map[old_idx] for new_idx, old_idx in enumerate(sorted_indices)}
    metadata = build_sampling_metadata(
        "connected", seed, linear_trans_mat, new_matrix, target_K,
        sorted_indices, repair_stats,
        extra={"start_state": start_state, "connected_fallback_count": connected_fallback_count,
               "disconnected_fill_count": disconnected_fill_count, "top_m": top_m},
    )

    return new_matrix, new_gmms, new_map, metadata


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
    linear_trans = trans[1].copy() 
    
    for phn1, phone1 in trans[0].items():
        for phn2, phone2 in trans[0].items():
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
            b_path = os.path.join(self.output_dir, f"{base_name}_B.txt")
            np.savetxt(b_path, b_matrix, delimiter='\t')

            print(f"{base_name} shap[0]: {b_matrix.shape[0]} shape[1] {b_matrix.shape[1]}")
            
            return f"Processed: {base_name} (T={observation.shape[0]})"
        except Exception as e:
            return f"Error processing {base_name}: {str(e)}"

def process_export(output_dir, iscpfname, ihmmfname, target_K=None, target_T=512, target_N=10, sample_mode="snowball", seed=26):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    print(">>> 1. Parsing HMM...")
    with open(ihmmfname) as ihmmf:
        n_states, transitions, gmms = parse_hmm(ihmmf)

    print(">>> 2. Precomputing GMMs...")
    gmms_ = precompute_det_inv(gmms, transitions[0])
    map_states_to_phones = phones_mapping(gmms, transitions[0])

    print(">>> 3. Initializing Transitions (Flat/Uniform for simplicity)...")
    transitions = initialize_transitions(transitions)

    print(">>> 4. Creating Linear Transition Matrix (A)...")
    _, full_log_matrix = penalty_scale_linear(transitions, insertion_penalty_linear=1.0, scale_factor=1.0)

    if sample_mode == "snowball":
        reduced_matrix, reduced_gmms, reduced_map, sampling_metadata = perform_snowball_sampling(
            full_log_matrix, gmms_, map_states_to_phones, target_K, seed=seed
        )
    elif sample_mode == "connected":
        reduced_matrix, reduced_gmms, reduced_map, sampling_metadata = perform_connected_sampling(
            full_log_matrix, gmms_, map_states_to_phones, target_K, seed=seed
        )
    else:
        raise ValueError(f"Unsupported sample_mode: {sample_mode}")
    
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

    # 按 K 保存模型矩阵，避免 real_scale_matrix 中不同规模相互覆盖。
    model_suffix = str(n_states_reduced)
    np.savetxt(os.path.join(output_dir, f"A_{model_suffix}.txt"), reduced_matrix, delimiter='\t')
    
    pi_prob_vector = np.exp(pi_vector)
    if pi_prob_vector.sum() > 0:
        pi_prob_vector /= pi_prob_vector.sum()
    np.savetxt(os.path.join(output_dir, f"Pi_{model_suffix}.txt"), pi_prob_vector)
    
    with open(os.path.join(output_dir, "state_map.txt"), "w") as f:
        for k, v in reduced_map.items():
            f.write(f"{k} {v}\n")

    with open(os.path.join(output_dir, "sampling_metadata.json"), "w", encoding="utf-8") as f:
        json.dump(sampling_metadata, f, indent=2, ensure_ascii=False, default=json_numpy_default)

    print(f">>> Saved A_{model_suffix}.txt shape: {reduced_matrix.shape}")
    print(f">>> Saved Pi_{model_suffix}.txt shape: {pi_vector.shape}")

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

    # =========== 新增部分：读取B，截断与拼接 ===========
    print(f"\n>>> 8. Post-processing: Truncating and concatenating B matrices into {target_N} files of length {target_T}...")
    b_files = [os.path.join(output_dir, f) for f in os.listdir(output_dir) if f.endswith("_B.txt")]
    b_files.sort()

    if not b_files:
        print("Error: No _B.txt files found for post-processing.")
        return

    out_count = 0
    buffer = []
    file_idx = 0
    K_actual = n_states_reduced

    while out_count < target_N:
        curr_file = b_files[file_idx % len(b_files)] # 当文件不够时，自动循环取值
        # ndmin=2 确保即使只有一行也会被当作二维矩阵处理
        b_mat = np.loadtxt(curr_file, delimiter='\t', ndmin=2) 
        
        if b_mat.size > 0:
            buffer.append(b_mat)
        
        if buffer:
            combined = np.vstack(buffer)
            
            # 当累积的行数满足指定长度 T 时，进行截断并输出
            while combined.shape[0] >= target_T and out_count < target_N:
                chunk = combined[:target_T, :]
                out_count += 1
                out_filename = os.path.join(output_dir, f"B_{K_actual}_{target_T}_{out_count}.txt")
                np.savetxt(out_filename, chunk, delimiter='\t')
                print(f"Saved chunk: {out_filename} (Shape: {chunk.shape})")
                
                # 截取掉已经保存的部分，保留剩余数据进入下一个文件
                combined = combined[target_T:, :]
            
            # 更新缓存，等待加载下一个文件
            buffer = [combined] if combined.shape[0] > 0 else []
            
        file_idx += 1

    print(">>> Done.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export HMM Matrices (A, B, Pi, O) to NumPy format.")
    
    parser.add_argument('output_dir', help='Directory to save .npy files.')
    parser.add_argument('input_scp_fname', help='Path to the input SCP file list.')
    parser.add_argument('input_hmm_fname', help='Path to the HMMdefs file.')
    parser.add_argument('--K', type=int, default=None, dest='target_K',
                        help='Target state space size for state sampling.')
    # ============ 新增参数 T 和 N ============
    parser.add_argument('--T', type=int, default=512, help='Sequence length for output B matrices.')
    parser.add_argument('--N', type=int, default=10, help='Total number of truncated B files to output.')
    parser.add_argument('--sample-mode', choices=['snowball', 'connected'], default='snowball',
                        help='State sampling strategy for reducing the real HMM graph.')
    parser.add_argument('--seed', type=int, default=26, help='Random seed for reproducible sampling.')

    args = parser.parse_args()
    
    process_export(
        args.output_dir, 
        args.input_scp_fname, 
        args.input_hmm_fname, 
        target_K=args.target_K,
        target_T=args.T,
        target_N=args.N,
        sample_mode=args.sample_mode,
        seed=args.seed
    )