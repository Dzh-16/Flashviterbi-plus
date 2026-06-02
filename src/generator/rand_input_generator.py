import numpy as np
import argparse, os
import sys
from collections import deque

def has_cycle_kahn(matrix):
    """ 使用 Kahn 算法检测环 (仅用于最终验证) """
    n_nodes = matrix.shape[0]
    in_degree = np.sum(matrix > 0, axis=0)
    queue = deque(np.where(in_degree == 0)[0])
    visited_count = 0
    
    while queue:
        u = queue.popleft()
        visited_count += 1
        neighbors = np.where(matrix[u, :] > 0)[0]
        for v in neighbors:
            in_degree[v] -= 1
            if in_degree[v] == 0:
                queue.append(v)
    
    return visited_count < n_nodes

def create_transition_matrix(n_nodes, prob, sd, type):
    np.random.seed(sd)
    matrix = np.zeros((n_nodes, n_nodes))

    if type == 'rand':
        # 1. 计算总单元格数和目标边数
        total_possible_edges = n_nodes * n_nodes
        n_edges = int(round(total_possible_edges * prob))
        
        # 2. 随机抽取 n_edges 个不重复的线性索引
        # 使用 choice 直接从 [0, N*N) 中选出坐标
        indices = np.random.choice(total_possible_edges, size=n_edges, replace=False)
        
        # 3. 将线性索引转换为二维坐标并填充
        rows = indices // n_nodes
        cols = indices % n_nodes
        matrix[rows, cols] = np.random.uniform(0.01, 1.0, size=n_edges)
    
    elif type == 'dag':
        # --- DAG 模式: 严格上三角 ---
        for i in range(n_nodes):
            candidates = np.arange(i + 1, n_nodes)
            n_candidates = len(candidates)
            if n_candidates == 0: continue
            
            n_edges = np.random.binomial(n_candidates, p=prob)
            if n_edges > 0:
                targets = np.random.choice(candidates, size=n_edges, replace=False)
                matrix[i, targets] = np.random.uniform(0.01, 1, size=n_edges)
                
    else:
        print(f"  > Constructing graph with Global Ring (Big Loop) and Local Back-edges (Small Loops)...")
        
        # 1. 强制构建“大环” (The Backbone Ring)
        # 形成 0 -> 1 -> 2 ... -> K-1 -> 0
        # 这样保证了整个图是连通的，且有一个最大环
        for i in range(n_nodes):
            target = (i + 1) % n_nodes
            matrix[i, target] = np.random.uniform(0.5, 1.0) # 骨架权重给高一点

        # 2. 强制构建“小环” (Small Loops / Self Loops)
        # 随机挑选约 20%-30% 的节点添加自环或短回边
        n_small_loops = max(1, int(n_nodes * 0.3))
        
        # A. 添加自环 (i -> i)
        self_loop_targets = np.random.choice(n_nodes, size=n_small_loops, replace=False)
        for idx in self_loop_targets:
            matrix[idx, idx] = np.random.uniform(0.1, 0.5)

        # B. 添加短回边 (i -> i-2)，形成长度为3的小局部环
        if n_nodes > 3:
            for _ in range(max(1, int(n_nodes * 0.2))):
                src = np.random.randint(2, n_nodes)
                tgt = src - 2 # 回跳两步
                matrix[src, tgt] = np.random.uniform(0.1, 0.5)

        # 3. 添加随机噪声连接 (Random Noise)
        # 遍历所有可能的空位，按 prob 概率填充，增加随机性
        # 注意：不要覆盖掉刚才建立的骨架
        for i in range(n_nodes):
            for j in range(n_nodes):
                if matrix[i, j] == 0: # 仅处理空位
                    if np.random.random() < prob:
                        matrix[i, j] = np.random.uniform(0.01, 0.3)

    # 4. 行归一化
    row_sums = matrix.sum(axis=1, keepdims=True)
    matrix = np.divide(matrix, row_sums, out=np.zeros_like(matrix), where=row_sums!=0)
    
    return matrix

def create_emission_matrix(n_states, n_observables, sd, pB=1.0):
    """
    生成观测矩阵 B，并引入稀疏度
    :param sparsity: 0.0 表示全密集，0.9 表示 90% 的观测概率为 0
    """
    np.random.seed(sd)
    B = np.random.uniform(0.1, 1, (n_states, n_observables))
    
    if pB < 1.0:
        mask = np.random.rand(n_states, n_observables) > 1-pB
        B = B * mask
        
        row_sums = B.sum(axis=1)
        zero_rows = np.where(row_sums == 0)[0]
        
        for r in zero_rows:
            rand_obs = np.random.randint(0, n_observables)
            B[r, rand_obs] = np.random.uniform(0.1, 1.0)

    B /= B.sum(axis=1, keepdims=True)
    return B

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-s', '--seed', type=int, required=True)
    parser.add_argument('-n', '--n_ob', type=int, required=True)
    parser.add_argument('-K', '--n_states', type=int, required=True)
    parser.add_argument('-T', '--time_steps', type=int, required=True)
    parser.add_argument('-pA', '--probA', type=float, required=True)
    parser.add_argument('-pB', '--probB', type=float, default=1.0)
    parser.add_argument('--type', type=str, choices=['dag', 'cyclic', 'rand'], default='rand')

    args = parser.parse_args()
    
    # 路径设置
    output_dir = './FLASH/src/input/simu'
    if not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok=True)

    print(f"Generating Data K:{args.n_states} T:{args.time_steps} S:{args.seed}")
    
    # 生成矩阵
    A = create_transition_matrix(args.n_states, args.probA, args.seed, args.type)
    B = create_emission_matrix(args.n_states, args.n_ob, args.seed, args.probB)
    pi = np.full(args.n_states, 1.0 / args.n_states)
    
    # 生成观测
    np.random.seed(args.seed)
    y = np.random.randint(0, args.n_ob, size=args.time_steps)

    # 保存
    suffix = f"K{args.n_states}_T{args.time_steps}_pA{args.probA:.3f}_pB{args.probB:.3f}_s{args.seed}_{args.type}"
    fmt = '%.16f'
    np.savetxt(os.path.join(output_dir, f'A_{suffix}.txt'), A, fmt=fmt)
    np.savetxt(os.path.join(output_dir, f'B_{suffix}.txt'), B, fmt=fmt)
    np.savetxt(os.path.join(output_dir, f'Pi_{suffix}.txt'), pi, fmt=fmt, newline=' ')
    np.savetxt(os.path.join(output_dir, f'ob_{suffix}.txt'), y, fmt='%d', newline=' ')
    
    print(f"Saved to {output_dir}")

if __name__ == '__main__':
    main()