#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Viterbi 基于 HTK HMM + GMM 发射概率的强制对齐/解码脚本（Python 3.x 版本）
-------------------------------------------------------------------------------
本文件在原始 Python 2.x 代码基础上迁移至 Python 3，并添加了中文注释与文档字符串。

主要功能：
1) 解析 HTK 的 HMMdefs，提取每个音素的状态转移矩阵与 GMM 参数；
2) 计算每一帧在各个 HMM 状态上的对数似然（GMM 发射概率）；
3) 构建跨音素的转移概率（可选：统一先验、ARPA/MIT 回退 bigram、矩阵形式 bigram、或 wordnet）；
4) 对跨音素转移施加**插入惩罚**与**语言模型缩放因子**（都在 log 空间中处理）；
5) 对每条输入（由 SCP 列表给出）运行 Viterbi，输出 MLF 格式结果（可选 phones-only）。

依赖：
- Python 3.x；
- numpy；
- htkmfc（自定义/第三方模块，用于读取 HTK 的 *.mfc 特征，需兼容 Python 3）；

注意：
- 代码包含大量对 HTK 工具链的约定（如 !ENTER / !EXIT 等特殊符号）；
- 许多“硬编码”在注释中已标出；
- 代码使用 multiprocessing.Pool 并行处理 SCP 文件中的多条音频。
"""

import numpy as np
from numpy import linalg
import functools
import sys
import math
import pickle
import argparse
from collections import defaultdict, deque
import htkmfc
import itertools
from multiprocessing import Pool, cpu_count

# -----------------------------------------------------------------------------
# 全局开关/超参数（可通过命令行覆盖）
# -----------------------------------------------------------------------------
VERBOSE = False
epsilon = 1E-6         # 浮点稳定性使用
epsilon_log = 1E-80    # 避免 log(0) 的极小数


class Phone:
    """表示一个音素（phone），并记录其在全局状态序列中的索引区间。

    Attributes
    ----------
    phn_id : int
        音素的序号（解析顺序产生）。
    phn : str
        音素名（如 'aa', '!ENTER' 等）。
    to_ind : list[int]
        该音素对应的（去除了 HMM 的首末虚状态后）各个**状态的全局索引**。
    """
    def __init__(self, phn_id, phn):
        self.phn_id = phn_id
        self.phn = phn
        # 储存该 phone 的所有“有效状态”的全局索引（跨所有 phone 的拼接）
        self.to_ind = []

    def update(self, indice):
        """将某个状态的全局索引追加到该 phone 下。"""
        self.to_ind.append(indice)

    def __repr__(self):
        return self.phn + ": " + str(self.phn_id) + str(self.to_ind) + '\n'


# -----------------------------------------------------------------------------
# 一些小工具函数
# -----------------------------------------------------------------------------

def clean(s):
    """去除字符串两端空白与行尾换行。"""
    return s.strip().rstrip('\n')


def eval_gauss_mixt(v, gmixt):
    """（未在主流程中使用）计算单帧向量 v 在单个 GMM 状态上的概率。

    Parameters
    ----------
    v : ndarray(shape=(D,))
        特征向量。
    gmixt : tuple(list, ndarray, ndarray)
        (pi, mu, inv_sigma) 形式的高斯混合参数。

    Returns
    -------
    float
        该帧在此混合上的**线性域概率**（非对数）。

    说明：主流程使用的是 `compute_likelihoods` 的向量化实现。
    """
    assert(len(gmixt[0]) == gmixt[1].shape[0] == gmixt[2].shape[0])

    def eval_gauss_comp(mix_comp):  # 闭包：计算单个混合分量
        pi_k, mu_k, sigma_k_inv = mix_comp
        return pi_k * math.exp(-0.5 * np.dot((v - mu_k).T,
                    np.dot(sigma_k_inv, v - mu_k)))

    return functools.reduce(lambda x, y: x + y, map(eval_gauss_comp,
        zip(gmixt[0], gmixt[1], gmixt[2])))


def precompute_det_inv(gmms, transitions_dict):
    """预处理 GMM 参数：将每个状态的各混合分量转换为向量化所需形式。

    输入 `gmms` 的结构：
        gmms[phn] = [ state0_components, state1_components, ... ]
    
    `transitions_dict` 即 `parse_hmm` 返回的 `transitions[0]`，
    用于保证迭代顺序与全局状态顺序一致。

    返回：按**全局状态顺序**线性展开后的列表，
    每个元素是一个三元组 (pis, mus, inv_sigmas)：
        - pis:        shape=(K,), 已乘以 1/sqrt(det(2πΣ)) 的混合权重
        - mus:        shape=(D, K), 每列为一个分量的均值
        - inv_sigmas: shape=(D, K), 对角协方差的元素取 1/σ²

    提示：这里假设协方差为对角矩阵，因而 det(2πΣ) = ∏(2πσ²_d)。
    """
    ret = []
    
    # 按 phone 的解析顺序 (phn_id) 排序，以确保全局状态顺序
    sorted_phones = sorted(transitions_dict.items(), key=lambda item: item[1].phn_id)

    for phn, _ in sorted_phones:
        gm = gmms[phn] # 从 gmms 字典中按正确的顺序提取
        for gm_st in gm:  # 遍历该 phone 的每个“有效状态”（剔除 HMM 首末虚状态）
            pi_k = []
            mu_k = []
            inv_sqrt_det_sigma = []
            inv_sigma = []
            for component in gm_st:
                pi_k.append(component[0])          # 混合权重 π_k
                mu_k.append(component[1])          # 均值向量 μ_k
                sigma2_k = component[2]            # 方差向量（对角）σ²
                # 1/sqrt(det(2πΣ))，Σ 为对角阵：diag(σ²)
                inv_sqrt_det_sigma.append(1.0 / np.sqrt(linalg.det(2 * np.pi * np.diag(sigma2_k))))
                # inv_sigma 存储对角元素的倒数：1/σ²
                inv_sigma.append(1.0 / np.array(sigma2_k))
                # 数值一致性校验：inv(diag(σ²)) 的对角应等于 1/σ²
                assert((inv_sigma[-1] == np.diag(linalg.inv(np.diag(sigma2_k)))).all())
            # 统一打包成三元组，方便之后向量化计算
            ret.append((np.array(pi_k) * np.array(inv_sqrt_det_sigma),
                    np.array(mu_k).T,
                    np.array(inv_sigma).T))
    return ret


def compute_likelihoods(gmms_, mat):
    """计算所有帧在所有**全局状态**上的对数似然。

    Parameters
    ----------
    gmms_ : list[tuple(ndarray, ndarray, ndarray)]
        由 `precompute_det_inv` 生成的三元组列表，顺序与全局状态顺序一致。
    mat : ndarray(shape=(T, D))
        输入特征矩阵（T 帧 × D 维）。

    Returns
    -------
    ndarray(shape=(T, N_states))
        每一帧在每个状态上的**对数**似然。

    说明
    ----
    采用完全向量化的 GMM 似然计算：
        - 对每个状态，构建 (T, D, K) 的张量来表示 x - μ_k；
        - 按对角协方差进行逐维加权求和；
        - 组合混合权重（已包含 1/sqrt(det(2πΣ))）。
    """
    ret = np.ndarray((mat.shape[0], len(gmms_)), dtype="float64")
    ret[:] = 0.0
    for state_id, mixture in enumerate(gmms_):
        pis, mus, inv_sigmas = mixture
        # N_mixtures = len(pis) = mus.shape[1] = inv_sigmas.shape[1]
        # N_features = mus.shape[0] = inv_sigmas.shape[0]
        assert(pis.shape[0] == mus.shape[1])
        assert(pis.shape[0] == inv_sigmas.shape[1])
        # x_minus_mus 形状：(T, D, K)，每列为 x_t - μ_k
        x_minus_mus = np.ndarray((mat.shape[0], mus.shape[0], mus.shape[1]))
        x_minus_mus.T[:,] = mat.T  # 将每个分量都填入相同的 x_t
        x_minus_mus -= mus         # 广播减去每个混合的 μ_k
        x_minus_mus = x_minus_mus ** 2
        x_minus_mus *= inv_sigmas  # 按 1/σ² 做逐维加权
        components = np.exp(-0.5 * x_minus_mus.sum(axis=1))  # (T, K)
        # 与 pis 相乘并对 K 求和，然后取 log
        ret[:, state_id] = np.log(np.dot(components, pis))
    return ret


def padding(nframes, x):
    """对 HTK *.mfc 特征做前后帧补零拼接（上下文窗）。

    Parameters
    ----------
    nframes : int
        窗长（奇数），例如 3/5/7 等。
    x : ndarray(shape=(T, D))
        原始帧特征。

    Returns
    -------
    ndarray(shape=(T, nframes*D))
        每一帧由其前后 (nframes-1)/2 帧补零拼成的上下文特征。
    """
    ba = (nframes - 1) // 2
    x_f = np.zeros((x.shape[0], nframes * x.shape[1]), dtype='float32')
    for i in range(x.shape[0]):
        # 取 [i-ba, i+ba] 的片段并平铺，不足处用 0 补齐
        x_f[i] = np.pad(x[max(0, i-ba):i+ba+1].flatten(),
                (max(0, (ba-i) * x.shape[1]), max(0,
                    ((i+ba+1) - x.shape[0]) * x.shape[1])),
                'constant', constant_values=(0,0))
    return x_f


def phones_mapping(gmms, transitions_dict):
    """为每个**全局状态**生成对应的 phone[state_id] 字符串。

    `transitions_dict` 即 `parse_hmm` 返回的 `transitions[0]`，
    用于保证迭代顺序与全局状态顺序一致。

    HTK HMM 的有效状态通常从 2 开始计（去掉 <BEGIN>/<END>）。因此输出形如：
        'aa[2]', 'aa[3]', 'aa[4]', 'bb[2]', ...
    """
    map_states_to_phones = {}
    i = 0
    
    # 按 phone 的解析顺序 (phn_id) 排序，以确保全局状态顺序
    sorted_phones = sorted(transitions_dict.items(), key=lambda item: item[1].phn_id)

    for phn, _ in sorted_phones:
        gm = gmms[phn] # 从 gmms 字典中按正确的顺序提取
        st_id = 2
        for gm_st in gm:
            map_states_to_phones[i] = phn + "[" + str(st_id) + "]"
            i += 1
            st_id += 1
    return map_states_to_phones


def string_mlf(map_states_to_phones, states, phones_only=False):
    """将回溯得到的状态序列格式化为 MLF 文本片段。

    Parameters
    ----------
    map_states_to_phones : dict[int, str]
        全局状态索引 -> 'phone[state]' 的映射。
    states : deque[(state_idx, log_prob)]
        Viterbi 回溯的最佳路径（逐帧最优状态及其 log 概率）。
    phones_only : bool
        True 则仅输出 phone 序列；False 还包含状态级别与累计概率。
    """
    s = []
    previous_phone = ''
    previous_state = ''
    total_prob = 0.0
    n_timesteps_collapsed = 0
    tmp_s = ''
    for state, prob in states:
        state_s = map_states_to_phones[state]
        phone = state_s.split('[')[0]
        # 注：这里并未做强制对齐的时间戳（TO-DO 标注提示）
        if phone != previous_phone:
            tmp_s += phone + ' '
            previous_phone = phone
            total_prob = prob  # 累积概率（phones_only 时无实际输出）
            n_timesteps_collapsed = 1
        if not phones_only and state_s != previous_state:
            tmp_s += state_s + ' '
            if len(s):
                # 为上一行补上累计概率与平均概率
                s[-1] = s[-1] + str(total_prob) + ' ' + str(
                        total_prob/n_timesteps_collapsed)
            previous_state = state_s
            total_prob = prob
            n_timesteps_collapsed = 1
        else:
            total_prob += prob
            n_timesteps_collapsed += 1
        if len(tmp_s):
            s.append(tmp_s)
            tmp_s = ''
    if not phones_only:
        # 为最后一行补上累计概率与平均概率
        s[-1] = s[-1] + str(total_prob) + ' ' + str(
                total_prob/n_timesteps_collapsed)
    s.append('')
    return '\n'.join(s)


def viterbi(likelihoods, transitions, map_states_to_phones,
        using_bigram=False):
    """在已给定“帧×状态”对数似然矩阵上运行 Viterbi。

    Parameters
    ----------
    likelihoods : ndarray(shape=(T, N))
        每帧每状态的**对数**似然。
    transitions : tuple(dict[str, Phone], ndarray(shape=(N, N)))
        (phone 查找表, 状态转移的**对数**概率矩阵)。
    map_states_to_phones : dict[int, str]
        全局状态到 'phone[state]' 的映射。
    using_bigram : bool
        若 True，按照特殊 phone（!ENTER/h# 与 !EXIT/h#）作为序列起止约束。

    Returns
    -------
    states, posteriors
        states: deque[(state_idx, log_prob)] 最优路径（逐帧）
        posteriors: ndarray 与 likelihoods 同形，存放 Viterbi 动态规划表
    """

    starting_state = None
    ending_state = None
    for state, phone in map_states_to_phones.items():
        if using_bigram:
            # 注：此处对起止符号做了硬编码（TODO：建议改为可配置）
            if phone == '!ENTER[2]' or phone == 'h#[2]':
                starting_state = state
            if phone == '!EXIT[4]' or phone == 'h#[4]':
                ending_state = state

    posteriors = np.ndarray((likelihoods.shape[0], likelihoods.shape[1]))
    posteriors[:] = -1000000.0  # 负无穷近似（log 空间）
    posteriors[0] = likelihoods[0]

    backpointers = np.ndarray((likelihoods.shape[0]-1, likelihoods.shape[1]),
            dtype=int)
    backpointers[:] = -1

    if using_bigram:
        # 若使用 bigram，则第一帧只允许从起始状态开始
        nonnulls = [starting_state]
    else:
        # 否则允许所有非 -inf 的状态作为起点
        nonnulls = [jj for jj, val in enumerate(posteriors[0]) if val > -1000000.0]

    log_transitions = transitions[1]  # 已在 penalty_scale 中转为 log

    # ----------------------
    # 主 Viterbi 循环（纯 Python 实现，原 scipy.weave C 加速版本已废弃）
    # ----------------------
    for i in range(1, likelihoods.shape[0]):
        for j in range(likelihoods.shape[1]):
            max_ = -1000000000000.0  # 极小 log 值
            max_ind = -2
            for k in nonnulls:
                # 若转移概率近似为 -inf，则跳过
                if log_transitions[k][j] < max_:
                    continue
                tmp_prob = posteriors[i-1][k] + log_transitions[k][j]
                if tmp_prob > max_:
                    max_ = tmp_prob
                    max_ind = k
            posteriors[i][j] = max_ + likelihoods[i][j]
            backpointers[i-1][j] = max_ind
        # 仅保留当前帧中“非 -inf”的候选状态，减少无谓计算
        nonnulls = [jj for jj, val in enumerate(likelihoods[i]) if val > -1000000.0]
        if len(nonnulls) == 0:
            print(">>>>>>>>>>> NONNULLS IS EMPTY", i, likelihoods.shape[0], file=sys.stderr)

    # 回溯阶段：若使用 bigram，则强制以 ending_state 结尾
    if using_bigram:
        states = deque([(ending_state, posteriors[likelihoods.shape[0]-1][ending_state])])
    else:
        states = deque([(posteriors[likelihoods.shape[0]-1].argmax(), posteriors[likelihoods.shape[0]-1].max())])

    for i in range(likelihoods.shape[0] - 2, -1, -1):
        states.appendleft((backpointers[i][states[0][0]], posteriors[i][backpointers[i][states[0][0]]]))

    # 可选：将矩阵与路径保存为 .mat 调试（原始代码中已注释）
    return states, posteriors


# -----------------------------------------------------------------------------
# 语言模型与转移矩阵相关的解析与构建
# -----------------------------------------------------------------------------

def parse_wdnet(trans, iwdnf):
    """解析 HTK 的 wordnet（由 HBuild 生成，包含 bigram）并写入跨-phone 转移。"""
    indices_to_phones = {}
    n_phones = 0
    bp = {}  # buffer prob：在第一次修改终止状态转移前记录剩余概率质量
    for line in iwdnf:
        line = line.rstrip('\n').split()
        ident = line[0][0:2]
        if ident == "N=":
            n_phones = int(line[0].split('=')[1])
        elif ident == "I=":
            indices_to_phones[line[0].split('=')[1]] = line[1].split('=')[1]
        elif ident == "J=":
            phn1 = indices_to_phones[line[1].split('=')[1]]
            phn2 = indices_to_phones[line[2].split('=')[1]]
            log_prob = float(line[3].split('=')[1])
            phone1 = trans[0][phn1]
            phone2 = trans[0][phn2]
            # 终止到起始的跨 phone 转移概率：占用“未被内部转移消耗的剩余概率”
            bp[phn1] = bp.get(phn1, 1.0 - trans[1][phone1.to_ind[-1]].sum(0))
            trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = bp[phn1] * np.exp(log_prob)

    assert(n_phones == len(indices_to_phones))
    for phn1, phone1 in trans[0].items():
        # 归一化终止状态的转移概率（因为存在 !EXIT 等特殊处理）
        trans[1][phone1.to_ind[-1]] /= trans[1][phone1.to_ind[-1]].sum(0)
        assert(1.0 - epsilon < trans[1][phone1.to_ind[-1]].sum(0) < 1.0 + epsilon)
    np.save(open('wdnet_transitions.npy', 'w'), trans[1])
    return trans


def initialize_transitions(trans, unibi=None, unigrams_only=False):
    """构建跨 phone 的转移概率矩阵：

    情况 1：无 LM，使用**均匀分布**；
    情况 2：使用自定义的（pickle）unigram/bigram 计数并做折扣；

    Parameters
    ----------
    trans : (dict, ndarray)
        (phone -> Phone, 状态转移矩阵（线性域概率）)。
    unibi : file-like
        打开的 pickle 文件，包含 (uni, bi, discounts)。
    unigrams_only : bool
        若 True 则忽略 bigram，仅使用 unigram。
    """
    uni = None
    bi = None
    if unibi != None:
        uni, bi, discounts = pickle.load(unibi)

    for phn1, phone1 in trans[0].items():
        if phn1 == '!EXIT':  # TODO: 硬编码，!EXIT 不再转出
            trans[1][phone1.to_ind[-1]][:] = 0.0
            trans[1][phone1.to_ind[-1]][phone1.to_ind[-1]] = 1.0
            continue

        already_in_prob = trans[1][phone1.to_ind[-1]][phone1.to_ind[-1]]
        to_distribute = (1.0 - already_in_prob)  # 留给跨 phone 的概率质量
        value = to_distribute / (len(trans[0]) - 1)  # 均匀分布（排除 !ENTER）
        for phn2, phone2 in trans[0].items():
            if phn2 == '!ENTER':  # TODO: 硬编码，禁止转移回 !ENTER
                trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = 0.0
                continue
            if bi != None:  # 使用 bigram
                if not unigrams_only and phn1 in bi:
                    if phn2 in bi[phn1]:
                        value = to_distribute * bi[phn1][phn2]
                    else:
                        value = to_distribute * discounts[phn1] * uni[phn1]
                else:
                    value = to_distribute * uni[phn1]
            trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = value
        # 由于近似与特殊 phone，做一次归一化
        trans[1][phone1.to_ind[-1]] /= trans[1][phone1.to_ind[-1]].sum(0)
        assert(1.0 - epsilon < trans[1][phone1.to_ind[-1]].sum(0) < 1.0 + epsilon)
    return trans


def penalty_scale(trans, insertion_penalty=0.0, scale_factor=1.0):
    """将跨 phone 的概率矩阵转为**对数**并施加插入惩罚与缩放。

    处理步骤：
    1) 对整张矩阵取 log（避免 log(0) 用 epsilon_log）；
    2) 对每一条**跨 phone**的边：乘以 scale_factor（语言模型缩放）并减去 insertion_penalty。

    返回 (dict, log_transition_matrix)。
    """
    log_trans = np.log(trans[1] + epsilon_log)
    for phn1, phone1 in trans[0].items():
        for phn2, phone2 in trans[0].items():
            log_trans[phone1.to_ind[-1]][phone2.to_ind[0]] *= scale_factor
            log_trans[phone1.to_ind[-1]][phone2.to_ind[0]] -= insertion_penalty
    print("Insertion penalty:", insertion_penalty, "and grammar scale factor:", scale_factor)
    return (trans[0], log_trans)


def parse_lm_matrix(trans, f):
    """解析“矩阵格式”的 bigram（自定义文本格式）并写入跨 phone 转移。

    支持形如“0.1*3”的 run-length 压缩写法，表示该概率重复 3 次。
    处理流程：
      - 首列是行 phone 名，后续列是对应列 phone 的条件概率 P(col|row)。
      - 对每个 row，按“剩余概率质量” * P(col|row) 写入跨 phone 转移。
    """
    import re
    l = [re.sub('[ ]+', ' ', line.rstrip('\n').replace('  ', ' '))
            for line in f]
    ll = []  # 分割后的每行
    p = {}   # p[A][B] = P(B|A)
    phones = []  # phone 的顺序
    for line in l:
        tmp = line.split()
        p[tmp[0]] = {}
        ll.append(tmp[1:])
        phones.append(tmp[0])
    for i, probs in enumerate(ll):
        j = 0
        tmp_probs = []
        for j, prob in enumerate(probs):
            if '*' in prob:
                pr, k = prob.split('*')
                for kk in range(int(k)):
                    tmp_probs.append(pr)
            else:
                tmp_probs.append(prob)
        assert(len(tmp_probs) == len(phones) == len(p.keys()))
        for j, prob in enumerate(tmp_probs):
            p[phones[i]][phones[j]] = float(prob)

    for phn1, d in p.items():
        phone1 = trans[0][phn1]
        buffer_prob = 1.0 - trans[1][phone1.to_ind[-1]].sum(0)
        assert(buffer_prob != 0.0)  # 若为 0 表示永远无法离开该 phone
        for phn2, prob in d.items():
            phone2 = trans[0][phn2]
            trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = buffer_prob * prob
        assert(1.0 - epsilon < trans[1][phone1.to_ind[-1]].sum(0) < 1.0 + epsilon)
    np.save(open('matrix_transitions.npy', 'w'), trans[1])
    return trans


def parse_lm(trans, f):
    """解析 ARPA MIT-LL 回退 bigram（log10 概率）并写入跨 phone 转移。

    文件结构：
      - 1-grams 段：给出每个 token 的 log10 P(w) 与（可选）回退权 b(w)
      - 2-grams 段：给出 log10 P(w2 | w1)

    这里按“剩余概率质量 * 概率”的方式写入跨 phone 转移，并做归一化。
    """
    p_1grams = {}
    b_1grams = {}
    p_2grams = defaultdict(lambda: {})  # p_2grams[A][B] = log10 P(B|A)
    # 解析文件
    parsing1grams = False
    parsing2grams = False
    parsed1grams = 0
    parsed2grams = 0
    for line in f:
        if clean(line) == "":
            continue
        if "1-grams" in line:
            parsing1grams = True
        elif "2-grams" in line:
            parsing1grams = False
            parsing2grams = True
        elif "end" == line[1:4]:
            break
        elif parsing1grams:
            l = clean(line).split()
            p_1grams[l[1]] = float(l[0])  # log10 P(w)
            if len(l) > 2:
                b_1grams[l[1]] = float(l[2])  # log10 backoff
            else:
                b_1grams[l[1]] = -10000000.0
            parsed1grams += 1
        elif parsing2grams:
            l = clean(line).split()
            if len(l) != 3:
                print("bad language model file format", file=sys.stderr)
                sys.exit(-1)
            p_2grams[l[1]][l[2]] = float(l[0])  # log10 P(w2|w1)
            parsed2grams += 1
    print("Parsed", parsed1grams, "1-grams, and", parsed2grams, "2-grams")

    # 将回退 bigram 写入跨 phone 转移（线性域）并进行归一化
    for phn1, b1_1g in b_1grams.items():
        phone1 = trans[0][phn1]
        buffer_prob = 1.0 - trans[1][phone1.to_ind[-1]].sum(0)
        assert(buffer_prob != 0.0)
        for phn2, p2_1g in p_1grams.items():
            phone2 = trans[0][phn2]
            log_prob = p2_1g + b1_1g  # 默认回退值
            if phn1 in p_2grams and phn2 in p_2grams[phn1]:
                log_prob = p_2grams[phn1][phn2]
            trans[1][phone1.to_ind[-1]][phone2.to_ind[0]] = buffer_prob * (10 ** log_prob)
        trans[1][phone1.to_ind[-1]] /= trans[1][phone1.to_ind[-1]].sum(0)
        assert(1.0 - epsilon < trans[1][phone1.to_ind[-1]].sum(0) < 1.0 + epsilon)
    np.save(open('ARPA-MIT_transitions.npy', 'w'), trans[1])
    return trans


# -----------------------------------------------------------------------------
# HMM 解析：读取 HTK HMMdefs 并构建“全局状态空间”的转移矩阵与 GMM 参数
# -----------------------------------------------------------------------------

def parse_hmm(f):
    """解析 HTK HMMdefs（参见 HTK Book Chapter 7）。

    返回：
        n_states_tot : int
            全局“有效状态”总数（所有 phone 的每个有效状态拼接而成）。
        transitions : (dict, ndarray)
            (phone -> Phone, 全局状态转移矩阵（线性域概率，含**phone 内部**转移）)
        gmms : dict[str, list[list[list]]]
            每个 phone 的每个有效状态的 GMM 组件列表。
    """
    l = f.readlines()
    n_phones = 0
    n_states_tot = 0
    for line in l:
        # ~h 标记一个新 HMM（phone）
        if '~h' in line:
            n_phones += 1
        elif '<NUMSTATES>' in line:
            # 减掉 HMM 的首末虚状态（所以 5 -> 3 个有效状态）
            n_states_tot += int(line.strip().split()[1]) - 2

    transitions = ({}, np.ndarray((n_states_tot, n_states_tot),
        dtype='float64'))

    gmms = {}
    
    phn = ""
    phn_id = -1
    current_states_numbers = 0  # 全局状态计数器
    for i, line in enumerate(l):
        if '~h' in line:
            phn = clean(line).split()[1].strip('"')
            phn_id += 1
            gmms[phn] = []
        elif '<STATE>' in line:
            gmms[phn].append([])
        elif '<MIXTURE>' in line:
            gmms[phn][-1].append([float(clean(line).split()[2])])  # π_k
        elif '<MEAN>' in line or '<VARIANCE>' in line:
            if not len(gmms[phn][-1]):
                gmms[phn][-1].append([1.0])  # 若未见 MIXTURE，默认权重 1.0
            gmms[phn][-1][-1].append(np.array(list(map(float,
                clean(l[i+1]).split())), dtype='float64'))
        elif '<TRANSP>' in line:
            n_st = int(clean(line).split()[1]) - 2  # 剔除 HMM 首末虚状态
            transitions[0][phn] = Phone(phn_id, phn)
            for j in range(n_st):
                # 为该 phone 的 j-th 有效状态分配全局索引
                transitions[0][phn].update(current_states_numbers + j)
                # 构建该 phone 内部的状态转移（行：from，列：to）
                transitions[1][current_states_numbers + j] = \
                    [0.0 for tmp_k in range(current_states_numbers)] + \
                    list(map(float, clean(l[i + j + 2]).split()[1:-1])) + \
                    [0.0 for tmp_k in range(n_states_tot
                        - current_states_numbers - n_st)]
            current_states_numbers += n_st
    assert(n_states_tot == current_states_numbers)
    return n_states_tot, transitions, gmms


class InnerLoop(object):  # 为 multiprocessing.map 规避可序列化限制
    """每个输入特征文件（SCP 一行）对应一次调用，完成：
        读取特征 -> 计算似然 -> Viterbi -> 生成 MLF 片段。
    """
    def __init__(self, comp_likelihoods, map_states_to_phones, transitions,
            using_bigram=False):
        self.comp_likelihoods = comp_likelihoods
        self.map_states_to_phones = map_states_to_phones
        self.transitions = transitions
        self.using_bigram = using_bigram

    def __call__(self, line):
        cline = clean(line)
        if VERBOSE:
            print(cline)
        # 读取 HTK 特征并计算对数似然矩阵
        likelihoods = self.comp_likelihoods(htkmfc.open_htk(cline).getall())

        # 运行 Viterbi 并转为 MLF 文本
        s = '"' + cline[:-3] + 'rec"\n' + \
                string_mlf(self.map_states_to_phones,
                        viterbi(likelihoods, self.transitions,
                            self.map_states_to_phones,
                            using_bigram=self.using_bigram)[0],
                        phones_only=True) + '.\n'
        return s


# -----------------------------------------------------------------------------
# 顶层流程
# -----------------------------------------------------------------------------

def process(ofname, iscpfname, ihmmfname, ilmfname=None,
        iwdnetfname=None, unibifname=None,
        insertion_penalty=2.5, scale_factor=1.0,
        matrix_bigram=True, unigrams_only=False):
    """端到端处理：解析 HMM/LM，计算似然，运行 Viterbi，输出 MLF。"""

    # 1) 解析 HMM（含 phone 内部状态转移与 GMM 参数）
    with open(ihmmfname) as ihmmf:
        n_states, transitions, gmms = parse_hmm(ihmmf)

    # 2) 预处理 GMM 参数，构建按全局状态顺序的三元组列表
    gmms_ = precompute_det_inv(gmms,transitions[0])
    map_states_to_phones = phones_mapping(gmms,transitions[0])

    # 偏函数：给输入特征矩阵返回“帧×状态”的对数似然
    likelihoods_computer = functools.partial(compute_likelihoods, gmms_)

    # 3) 解析并写入跨 phone 的转移（可三选一或均匀）：
    if iwdnetfname is not None:
        with open(iwdnetfname, encoding='utf-8') as iwdnf:
            transitions = parse_wdnet(transitions, iwdnf)
    elif ilmfname is not None:
        with open(ilmfname, encoding='utf-8') as ilmf:
            if matrix_bigram:
                transitions = parse_lm_matrix(transitions, ilmf)
            else:
                transitions = parse_lm(transitions, ilmf)
    elif unibifname is not None:
        with open(unibifname, 'rb') as ubf:
            transitions = initialize_transitions(transitions, ubf,
                    unigrams_only=unigrams_only)
    else:
        # 无 LM：在 phone 间做均匀转移
        transitions = initialize_transitions(transitions)

    # 4) 转为对数并施加插入惩罚与 LM 缩放
    transitions = penalty_scale(transitions,
            insertion_penalty=insertion_penalty, scale_factor=scale_factor)

    # 5) 遍历 SCP 并行处理
    list_mlf_string = []
    with open(iscpfname, encoding='utf-8') as iscpf:
        il = InnerLoop(likelihoods_computer,
                map_states_to_phones, transitions,
                using_bigram=(ilmfname is not None
                    or iwdnetfname is not None
                    or unibifname is not None))
        p = Pool(cpu_count())
        list_mlf_string = p.map(il, iscpf)

    # 6) 写出最终 MLF
    with open(ofname, 'w', encoding='utf-8') as of:
        of.write('#!MLF!#\n')
        for line in list_mlf_string:
            of.write(line)


# -----------------------------------------------------------------------------
# 命令行入口
# -----------------------------------------------------------------------------
if __name__ == "__main__":
    usage = """
    python3 viterbi.py OUTPUT.mlf INPUT_SCP INPUT_HMM
            [--p INSERTION_PENALTY] [--s SCALE_FACTOR]
            [--b INPUT_LM | --w WDNET | --ub UNIBI_LM]
            [--arpa] [--verbose]

    Language Model Options (mutually exclusive):
      --b INPUT_LM    HTK bigram file (matrix format by default, use --arpa for ARPA-MIT).
      --w WDNET       Wordnet file (bigram only).
      --ub UNIBI_LM   Pickled unigram/bigram file.
    """
    
    parser = argparse.ArgumentParser(description="Viterbi decoding script for HTK HMM+GMM.", usage=usage)
    
    # Positional arguments
    parser.add_argument('output_fname', help='Path to the output MLF file.')
    parser.add_argument('input_scp_fname', help='Path to the input SCP file list.')
    parser.add_argument('input_hmm_fname', help='Path to the HMMdefs file.')
    
    # Optional arguments for tuning
    parser.add_argument('--p', '--insertion_penalty', type=float, default=2.5, dest='insertion_penalty',
                        help='Insertion penalty for cross-phone transitions (default: 2.5).')
    parser.add_argument('--s', '--scale_factor', type=float, default=1.0, dest='scale_factor',
                        help='Language model scale factor (default: 1.0).')
    parser.add_argument('--verbose', action='store_true', help='Enable verbose output.')
    
    # Mutually exclusive language model options
    lm_group = parser.add_mutually_exclusive_group()
    lm_group.add_argument('--b', '--bigram_lm', dest='input_lm_fname',
                        help='Path to an HTK bigram file (matrix or ARPA-MIT).')
    lm_group.add_argument('--w', '--wdnet', dest='input_wdnet_fname',
                        help='Path to a wordnet file.')
    lm_group.add_argument('--ub', '--unibi_lm', dest='input_unibi_fname',
                        help='Path to a pickled unigram/bigram file.')

    # Option for the format of the --b file
    parser.add_argument('--arpa', action='store_true',
                        help='If using --b, specifies the LM is in ARPA-MIT format, not matrix format.')
    parser.add_argument('--unigrams_only', action='store_true',
                        help='If using --ub, use only unigrams.')

    args = parser.parse_args()

    # Update global VERBOSE setting
    VERBOSE = args.verbose
    
    if args.input_lm_fname:
        print("Initializing transitions with the bigram lm:", args.input_lm_fname)
    elif args.input_wdnet_fname:
        print("Initializing transitions with the wordnet:", args.input_wdnet_fname)
        print("WILL IGNORE OTHER LANGUAGE MODELS!")
    elif args.input_unibi_fname:
        print("Initializing transitions with the discounted bigram lm:", args.input_unibi_fname)
    else:
        print("Initializing transitions between phones uniformly.")
        
    process(args.output_fname, args.input_scp_fname, args.input_hmm_fname,
            ilmfname=args.input_lm_fname,
            iwdnetfname=args.input_wdnet_fname,
            unibifname=args.input_unibi_fname,
            insertion_penalty=args.insertion_penalty,
            scale_factor=args.scale_factor,
            matrix_bigram=(not args.arpa),
            unigrams_only=args.unigrams_only)