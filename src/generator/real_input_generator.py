import os,sys,copy,json
import numpy as np
from numpy import linalg
import functools
import argparse
import random
import tempfile
import shutil
import hashlib
from collections import defaultdict, deque
import htkmfc
from multiprocessing import Pool, cpu_count
from input_integrity import save_array_atomic,validate_b_file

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

def save_b_atomic(path, matrix, expected_shape):

    if matrix.shape != expected_shape or any(n <= 0 for n in expected_shape):
        raise ValueError(f"B shape {matrix.shape} != expected nonempty shape {expected_shape}")
    if not np.isfinite(matrix).all() or (matrix < 0).any():
        raise ValueError("B contains nonfinite or negative likelihoods")
    save_array_atomic(path,matrix,delimiter='\t')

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

    selected_indices = {0}          
    all_indices = set(range(N))
    current_node = 0

    attempts = 0
    max_attempts = target_K * 10 

    while len(selected_indices) < target_K and attempts < max_attempts:
        attempts += 1

        probs = linear_trans_mat[current_node, :]
                     
        neighbors = np.where(probs > 0)[0]
        unselected_neighbors = [n for n in neighbors if n not in selected_indices]
        
        if unselected_neighbors:
                           
            next_node = rng.choice(unselected_neighbors)
            selected_indices.add(next_node)
            current_node = next_node
        else:

            remaining = list(all_indices - selected_indices)
            if not remaining: break

            next_node = rng.choice(remaining)
            selected_indices.add(next_node)
            current_node = next_node

    if len(selected_indices) < target_K:
        remaining = list(all_indices - selected_indices)
        needed = target_K - len(selected_indices)
        selected_indices.update(rng.sample(remaining, min(needed, len(remaining))))

    sorted_indices = sorted(list(selected_indices))
    print(f"Snowball: Final sampling count: {len(sorted_indices)}")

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
    transitions = ({}, np.zeros((n_states_tot, n_states_tot), dtype='float64'))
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
        elif '<ENDHMM>' in line:
            inhmm = False
        elif '~t' in line:
            tp = clean(line).split()[1].strip('"')
            if inhmm:
                n_st = len(TRAN[tp])
                transitions[0][phn] = Phone(phn_id, phn)
                for j in range(n_st):
                    transitions[0][phn].update(current_states_numbers + j)
                    transitions[1][current_states_numbers + j] =\
                        [0.0 for tmp_k in range(current_states_numbers)] +\
                        TRAN[tp][j] +\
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

    if current_states_numbers!=n_states_tot or sum(len(v) for v in gmms.values())!=n_states_tot:
        raise ValueError('HMM transition/state/GMM counts disagree')
    return n_states_tot, transitions, gmms

def initialize_transitions(trans):
                 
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
    def __init__(self, comp_likelihoods, output_dir, scp_dir=None, project_root=None,expected_states=None):
        self.comp_likelihoods = comp_likelihoods
        self.output_dir = output_dir
        self.scp_dir = scp_dir
        self.project_root = project_root
        self.expected_states=expected_states

    @staticmethod
    def output_name(line):
        parts=os.path.normpath(line.strip()).split(os.sep)
        parts=parts[-3:]
        parts[-1]=os.path.splitext(parts[-1])[0]
        return '_'.join(parts)+'_B.txt'

    def resolve_input_path(self, path):
        candidates = [path]

        if not os.path.isabs(path):
            if self.scp_dir:
                candidates.append(os.path.join(self.scp_dir, path))
            if self.project_root:
                stripped = path[2:] if path.startswith("./") else path
                candidates.append(os.path.join(self.project_root, stripped))

            if path.startswith("./"):
                candidates.append(path.replace("./", "./FLASH/", 1))
                candidates.append(path.replace("./", "./FlashPlus/", 1))
            else:
                candidates.append(os.path.join("./FLASH", path))
                candidates.append(os.path.join("./FlashPlus", path))

        for candidate in candidates:
            normalized = os.path.normpath(candidate)
            if os.path.exists(normalized):
                return normalized

        raise FileNotFoundError(" or ".join(os.path.normpath(candidate) for candidate in candidates))

    def __call__(self, line):
        cline = clean(line)

        name=self.output_name(cline)
        base_name=name[:-6]

        try:
            cline = self.resolve_input_path(cline)
                                   
            with htkmfc.HTKFeat_read(cline) as htk_reader:
                expected_frames = htk_reader.n_frames
                observation = htk_reader.getall()         
            if observation.ndim != 2 or observation.shape[0] != expected_frames or expected_frames <= 0:
                raise ValueError(f"invalid MFC frame count: {observation.shape}, expected {expected_frames}")
            if not np.isfinite(observation).all():
                raise ValueError("MFC contains nonfinite features")

            b_matrix = self.comp_likelihoods(observation)

            b_path = os.path.join(self.output_dir, f"{base_name}_B.txt")
            expected_states = self.expected_states if self.expected_states is not None else b_matrix.shape[1]
            save_b_atomic(b_path,b_matrix,(expected_frames,expected_states))
            validate_b_file(b_path,expected_states,expected_frames)

            print(f"{base_name} shap[0]: {b_matrix.shape[0]} shape[1] {b_matrix.shape[1]}")
            
            return f"Processed: {base_name} (T={observation.shape[0]})"
        except Exception as e:
            raise RuntimeError(f"Error processing {base_name}: {str(e)}") from e

def process_export(output_dir, iscpfname, ihmmfname, target_K=None, target_T=512, target_N=10, sample_mode="snowball", seed=26):

    output_dir=os.path.abspath(output_dir)
    if os.path.exists(output_dir) and (not os.path.isdir(output_dir) or os.listdir(output_dir)):
        raise ValueError('output directory must be absent or empty; use a new dataset directory')
    os.makedirs(os.path.dirname(output_dir),exist_ok=True)
    stage=tempfile.mkdtemp(prefix='.real_export_',dir=os.path.dirname(output_dir))
    try:
        _process_export_into(stage,iscpfname,ihmmfname,target_K,target_T,target_N,sample_mode,seed)
        if os.path.exists(output_dir) and os.listdir(output_dir):
            raise ValueError('output directory changed during export')
        os.replace(stage,output_dir)
    finally:
        if os.path.exists(stage):shutil.rmtree(stage)

def _process_export_into(output_dir, iscpfname, ihmmfname, target_K=None, target_T=512, target_N=10, sample_mode="snowball", seed=26):
    if target_T <= 0 or target_N <= 0:
        raise ValueError("target_T and target_N must be positive")
    if target_K is not None and target_K<=0:
        raise ValueError('target_K must be positive')
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    metadata_path = os.path.join(output_dir, "sampling_metadata.json")

    if os.path.exists(metadata_path):
        os.unlink(metadata_path)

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

    sampling_metadata["seed"] = seed
    sampling_metadata["sample_mode"] = sample_mode
    sampling_metadata["target_K"] = target_K
    sampling_metadata["target_T"] = target_T
    
    n_states_reduced = reduced_matrix.shape[0]
    pi_vector = np.ones(n_states_reduced, dtype=np.float64) * -1e10        
    
    start_found = False
    for idx, name in reduced_map.items():
                        
        if 'ENTER' in name or 'h#[2]' in name:
            pi_vector[idx] = 0.0        
            start_found = True
            print(f"Found Start State: Index {idx} ({name})")
    
    if not start_found:
        print("Warning: Start state (!ENTER/h#) not found in sampled graph. Using uniform Pi.")
        pi_vector[:] = np.log(1.0 / n_states_reduced)

    model_suffix = str(n_states_reduced)
    if not np.isfinite(reduced_matrix).all() or (reduced_matrix<0).any() or not np.allclose(reduced_matrix.sum(axis=1),1):
        raise ValueError('invalid sampled transition matrix')
    save_array_atomic(os.path.join(output_dir, f"A_{model_suffix}.txt"), reduced_matrix, delimiter='\t')
    
    pi_prob_vector = np.exp(pi_vector)
    if pi_prob_vector.sum() > 0:
        pi_prob_vector /= pi_prob_vector.sum()
    save_array_atomic(os.path.join(output_dir, f"Pi_{model_suffix}.txt"), pi_prob_vector)
    
    with open(os.path.join(output_dir, "state_map.txt"), "w") as f:
        for k, v in reduced_map.items():
            f.write(f"{k} {v}\n")

    print(f">>> Saved A_{model_suffix}.txt shape: {reduced_matrix.shape}")
    print(f">>> Saved Pi_{model_suffix}.txt shape: {pi_vector.shape}")

    print(">>> 7. Computing B for all files in SCP...")
    likelihoods_computer = functools.partial(compute_likelihoods, reduced_gmms)
    
    scp_dir = os.path.dirname(os.path.abspath(iscpfname))
    project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    exporter = ExportLoop(likelihoods_computer, output_dir, scp_dir=scp_dir, project_root=project_root,expected_states=n_states_reduced)
    
    with open(iscpfname, encoding='utf-8') as iscpf:
        files = [line.strip() for line in iscpf if line.strip()]

    if not files:
        raise ValueError("SCP has no input utterances")
    names=[exporter.output_name(line) for line in files]
    if len(set(names))!=len(names):
        raise ValueError('duplicate source IDs/output filenames in SCP')
                                                                                  
    workers=min(4,len(files),len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else cpu_count())
    with Pool(workers) as pool:
        results = pool.map(exporter, files)
    for result in results:
        print(result)

    print(f"\n>>> 8. Post-processing: Truncating and concatenating B matrices into {target_N} files of length {target_T}...")
    b_files = [os.path.join(output_dir,name) for name in names]
    b_files.sort()

    if not b_files:
        raise ValueError("No _B.txt files found for post-processing")

    out_count = 0
    buffer = []
    file_idx = 0
    K_actual = n_states_reduced

    while out_count < target_N:
        curr_file = b_files[file_idx % len(b_files)]                
                                     
        b_mat = np.loadtxt(curr_file, delimiter='\t', ndmin=2) 
        
        if b_mat.size == 0 or b_mat.shape[1] != K_actual or not np.isfinite(b_mat).all() or (b_mat < 0).any():
            raise ValueError(f"invalid source B: {curr_file}")
        buffer.append(b_mat)
        
        if buffer:
            combined = np.vstack(buffer)

            while combined.shape[0] >= target_T and out_count < target_N:
                chunk = combined[:target_T, :]
                out_count += 1
                out_filename = os.path.join(output_dir, f"B_{K_actual}_{target_T}_{out_count}.txt")
                save_b_atomic(out_filename,chunk,(target_T,K_actual))
                print(f"Saved chunk: {out_filename} (Shape: {chunk.shape})")

                combined = combined[target_T:, :]

            buffer = [combined] if combined.shape[0] > 0 else []
            
        file_idx += 1

    metadata_tmp = metadata_path + ".tmp"
    def sha(path):
        value=hashlib.sha256()
        with open(path,'rb') as stream:
            for chunk in iter(lambda:stream.read(1024*1024),b''):value.update(chunk)
        return value.hexdigest()
    sampling_metadata['outputs_sha256']={name:sha(os.path.join(output_dir,name)) for name in os.listdir(output_dir) if name.endswith('.txt')}
    sampling_metadata['hmmdefs_sha256']=sha(ihmmfname)
    sampling_metadata['source_mfc_sha256']={os.path.abspath(exporter.resolve_input_path(line)):sha(exporter.resolve_input_path(line)) for line in files}
    with open(metadata_tmp, "w", encoding="utf-8") as f:
        json.dump(sampling_metadata, f, indent=2, ensure_ascii=False, default=json_numpy_default)
    os.replace(metadata_tmp, metadata_path)

    print(">>> Done.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Export HMM Matrices (A, B, Pi, O) to NumPy format.")
    
    parser.add_argument('output_dir', help='Directory to save .npy files.')
    parser.add_argument('input_scp_fname', help='Path to the input SCP file list.')
    parser.add_argument('input_hmm_fname', help='Path to the HMMdefs file.')
    parser.add_argument('--K', type=int, default=None, dest='target_K',
                        help='Target state space size for state sampling.')
                                          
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
