import numpy as np
import argparse
from pathlib import Path
import sys
import tempfile
import shutil
import os
import json
import hashlib
from collections import deque
from input_integrity import save_array_atomic

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUTPUT_DIR = PROJECT_ROOT / 'build' / 'input' / 'simu'

def has_cycle_kahn(matrix):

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
                         
        total_possible_edges = n_nodes * n_nodes
        n_edges = int(round(total_possible_edges * prob))

        indices = np.random.choice(total_possible_edges, size=n_edges, replace=False)

        rows = indices // n_nodes
        cols = indices % n_nodes
        matrix[rows, cols] = np.random.uniform(0.01, 1.0, size=n_edges)
    
    elif type == 'dag':
                               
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

        for i in range(n_nodes):
            target = (i + 1) % n_nodes
            matrix[i, target] = np.random.uniform(0.5, 1.0)           

        n_small_loops = max(1, int(n_nodes * 0.3))

        self_loop_targets = np.random.choice(n_nodes, size=n_small_loops, replace=False)
        for idx in self_loop_targets:
            matrix[idx, idx] = np.random.uniform(0.1, 0.5)

        if n_nodes > 3:
            for _ in range(max(1, int(n_nodes * 0.2))):
                src = np.random.randint(2, n_nodes)
                tgt = src - 2       
                matrix[src, tgt] = np.random.uniform(0.1, 0.5)

        for i in range(n_nodes):
            for j in range(n_nodes):
                if matrix[i, j] == 0:        
                    if np.random.random() < prob:
                        matrix[i, j] = np.random.uniform(0.01, 0.3)

    row_sums = matrix.sum(axis=1, keepdims=True)
    matrix = np.divide(matrix, row_sums, out=np.zeros_like(matrix), where=row_sums!=0)
    
    return matrix

def create_emission_matrix(n_states, n_observables, sd, pB=1.0):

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
    parser.add_argument('--output-dir', type=Path, default=DEFAULT_OUTPUT_DIR)

    args = parser.parse_args()
    if min(args.n_states,args.n_ob,args.time_steps)<=0 or not 0<=args.probA<=1 or not 0<=args.probB<=1:
        parser.error('dimensions must be positive and probabilities must be in [0,1]')

    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Generating Data K:{args.n_states} T:{args.time_steps} S:{args.seed}")

    A = create_transition_matrix(args.n_states, args.probA, args.seed, args.type)
    B = create_emission_matrix(args.n_states, args.n_ob, args.seed, args.probB)
    pi = np.full(args.n_states, 1.0 / args.n_states)

    np.random.seed(args.seed)
    y = np.random.randint(0, args.n_ob, size=args.time_steps)

    suffix = f"K{args.n_states}_T{args.time_steps}_pA{args.probA:.3f}_pB{args.probB:.3f}_s{args.seed}_{args.type}"
    fmt = '%.16f'
    stage=Path(tempfile.mkdtemp(prefix='.simu_',dir=output_dir))
    marker=output_dir/f'{suffix}.complete.json'
    try:
        for name,array,options in [('A',A,dict(fmt=fmt)),('B',B,dict(fmt=fmt)),
                                   ('Pi',pi,dict(fmt=fmt,newline=' ')),('ob',y,dict(fmt='%d',newline=' '))]:
            if not np.isfinite(array).all() or (array<0).any():raise ValueError(f'invalid generated {name}')
            save_array_atomic(stage/f'{name}_{suffix}.txt',array,**options)
        hashes={}
        for path in stage.iterdir():
            sha=hashlib.sha256()
            with path.open('rb') as stream:
                for chunk in iter(lambda:stream.read(1024*1024),b''):sha.update(chunk)
            hashes[path.name]=sha.hexdigest()
        complete=dict(parameters={k:v for k,v in vars(args).items() if k!='output_dir'},outputs_sha256=hashes)
        temp_marker=stage/marker.name
        with temp_marker.open('w') as stream:
            json.dump(complete,stream,sort_keys=True);stream.flush();os.fsync(stream.fileno())
        if marker.exists():marker.unlink()
        for name in hashes:os.replace(stage/name,output_dir/name)
        os.replace(temp_marker,marker)
    finally:
        shutil.rmtree(stage)
    
    print(f"Saved to {output_dir}")

if __name__ == '__main__':
    main()
