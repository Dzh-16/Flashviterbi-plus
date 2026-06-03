import copy
import csv
import math
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PARAL_PROGRAM = 'FLASH-paral'
FORMAL_FLASH_PROGRAMS = ['FLASH-base', 'FLASH-opt', 'FLASH-nolock', 'FLASH-ws', 'FLASH-paral']
FORMAL_BS_PROGRAMS = ['FLASH-BS-base', 'FLASH-BS-opt', 'FLASH-BS-nolock', 'FLASH-BS-ws', 'FLASH-BS-paral']
FORMAL_ALL_PROGRAMS = FORMAL_FLASH_PROGRAMS + FORMAL_BS_PROGRAMS
COMMON_PROGRAM_SOURCES = {
    'vanilla Viterbi': 'vanilla Viterbi.c',
    'FLASH-base': 'FLASH-base.c',
    'FLASH-opt': 'FLASH-opt.c',
    'FLASH-nolock': 'FLASH-nolock.c',
    'FLASH-ws': 'FLASH-ws.c',
    'FLASH-paral': 'FLASH-paral.c',
    # Legacy aliases kept for old experiment scripts.
    'FLASH_Viterbi_multithread': 'FLASH-base.c',
    'FLASH_Viterbi_multithread_orin': 'FLASH-base.c',
    'FLASH_Viterbi_multithread_opt': 'FLASH-opt.c',
    'FLASH_Viterbi_multithread_nolock': 'FLASH-nolock.c',
    'FLASH_Viterbi_multithread_work': 'FLASH-ws.c',
    'FLASH_Viterbi_multithread_paral': 'FLASH-paral.c',
    'FLASH-BS-base': 'FLASH-BS-base.c',
    'FLASH-BS-opt': 'FLASH-BS-opt.c',
    'FLASH-BS-nolock': 'FLASH-BS-nolock.c',
    'FLASH-BS-ws': 'FLASH-BS-ws.c',
    'FLASH-BS-paral': 'FLASH-BS-paral.c',
    'FLASH_BS_Viterbi_multithread': 'FLASH-BS-base.c',
    'FLASH_BS_Viterbi_multithread_orin': 'FLASH-BS-base.c',
    'FLASH_BS_Viterbi_multithread_opt': 'FLASH-BS-opt.c',
    'FLASH_BS_Viterbi_multithread_nolock': 'FLASH-BS-nolock.c',
    'FLASH_BS_Viterbi_multithread_work': 'FLASH-BS-ws.c',
    'FLASH_BS_Viterbi_multithread_paral': 'FLASH-BS-paral.c',
}


def path_for(*parts):
    return PROJECT_ROOT.joinpath(*parts)


def ensure_dir(path):
    Path(path).mkdir(parents=True, exist_ok=True)


def simu_suffix(p):
    pA_str = f"{p['pA']:.3f}"
    pB_str = f"{p['pB']:.3f}"
    return f"K{p['K_STATE']}_T{p['obserRouteLEN']}_pA{pA_str}_pB{pB_str}_s{p['seed']}_{p['type']}"


def real_b_file(p):
    n_idx = p.get('n_idx', 1)
    return f"B_{p['K_STATE']}_{p['obserRouteLEN']}_{n_idx}.txt"


def build_paths(mode):
    common_path = path_for('src', 'program', 'common')
    return {
        'mode': mode,
        'data_path': path_for('src', 'input', mode),
        'result_path': path_for('src', 'result', mode),
        'modified_path': common_path / 'modified' / mode,
        'common_path': common_path,
    }


def check_and_generate_simu_data(p, data_path):
    generator_script = path_for('src', 'generator', 'rand_input_generator.py')
    suffix = simu_suffix(p)
    required_prefixes = ['A', 'B', 'Pi', 'ob']
    files_missing = any(not (data_path / f'{prefix}_{suffix}.txt').exists() for prefix in required_prefixes)

    if not files_missing and not p.get('force_generate', False):
        return

    print(f"[Run] Generating simu data for suffix: {suffix} ...")
    cmd = [
        sys.executable, str(generator_script),
        '-s', str(p['seed']),
        '-n', str(p.get('T_STATE', 50)),
        '-K', str(p['K_STATE']),
        '-T', str(p['obserRouteLEN']),
        '-pA', str(p['pA']),
        '-pB', str(p['pB']),
        '--type', p['type'],
    ]
    subprocess.run(cmd, check=True)
    print('[Run] Simu data generation complete.')


def check_and_generate_real_data(p, data_path):
    export_script = path_for('src', 'generator', 'real_input_generator.py')
    n_total = p.get('N', 10)
    files_missing = False

    if not (data_path / 'A.txt').exists() or not (data_path / 'Pi.txt').exists():
        files_missing = True
    for i in range(1, n_total + 1):
        if not (data_path / f"B_{p['K_STATE']}_{p['obserRouteLEN']}_{i}.txt").exists():
            files_missing = True
            break

    if not files_missing and not p.get('force_generate', False):
        return

    print(f"[Run] Generating real data: K={p['K_STATE']}, T={p['obserRouteLEN']}, N={n_total} ...")
    cmd = [
        sys.executable, str(export_script),
        str(data_path),
        str(path_for('data', 'test', 'test.scp')),
        str(path_for('src', 'generator', 'hmmdefs_tri')),
        '--K', str(p['K_STATE']),
        '--T', str(p['obserRouteLEN']),
        '--N', str(n_total),
        '--sample-mode', p.get('sample_mode', 'connected'),
        '--seed', str(p.get('seed', 26)),
    ]
    subprocess.run(cmd, check=True)
    print('[Run] Real data generation complete.')


def check_and_generate_data(mode, p, data_path):
    if mode == 'real':
        check_and_generate_real_data(p, data_path)
    else:
        check_and_generate_simu_data(p, data_path)


def replace_common_macros(content, mode, p, data_path):
    data_mode = 'FLASH_DATA_MODE_REAL' if mode == 'real' else 'FLASH_DATA_MODE_SIMU'
    t_state = p['obserRouteLEN'] if mode == 'real' else p.get('T_STATE', 50)
    sw_size = int(math.log(p['K_STATE'], 2) + 1) * 5
    suffix = simu_suffix(p)
    data_path_literal = str(data_path) + os.sep

    replacements = [
        (r'#define FLASH_DATA_MODE FLASH_DATA_MODE_\w+', f'#define FLASH_DATA_MODE {data_mode}'),
        (r'#define K_STATE \d+', f"#define K_STATE {p['K_STATE']}"),
        (r'#define T_STATE \d+', f'#define T_STATE {t_state}'),
        (r'#define obserRouteLEN \d+', f"#define obserRouteLEN {p['obserRouteLEN']}"),
        (r'#define MAX_THREADS \d+', f"#define MAX_THREADS {p['MAX_THREADS']}"),
        (r'#define SW_WARM_UP \d+', f'#define SW_WARM_UP {sw_size}'),
        (r'#define SW_LOOK_AHEAD \d+', f'#define SW_LOOK_AHEAD {sw_size}'),
        (r'#define BEAM_SEARCH_WIDTH [^\n]+', f"#define BEAM_SEARCH_WIDTH {p.get('BeamSearchWidth', p['K_STATE'])}"),
        (r'const char data_path\[\] = DATA_PATH_LITERAL;', f'const char data_path[] = "{data_path_literal}";'),
        (r'const char data_suffix\[\] = DATA_SUFFIX_LITERAL;', f'const char data_suffix[] = "{suffix}";'),
    ]
    for pattern, repl in replacements:
        content = re.sub(pattern, repl, content)
    return content


def replace_legacy_macros(content, mode, p, data_path):
    data_path_literal = str(data_path) + os.sep
    content = re.sub(r'#define K_STATE \d+', f"#define K_STATE {p['K_STATE']}", content)
    content = re.sub(r'#define T_STATE \d+', f"#define T_STATE {p.get('T_STATE', 50)}", content)
    content = re.sub(r'#define T_FRAME \d+', f"#define T_FRAME {p['obserRouteLEN']}", content)
    content = re.sub(r'#define obserRouteLEN \d+', f"#define obserRouteLEN {p['obserRouteLEN']}", content)
    content = re.sub(r'const char data_path\[\] = "[^"]*";', f'const char data_path[] = "{data_path_literal}";', content)

    if mode == 'simu':
        suffix = simu_suffix(p)
        content = re.sub(r'(snprintf\(path, sizeof\(path\), "%s%s_)[^"]+(\.txt",)', rf'\1{suffix}\2', content)
    if 'multithread' in content:
        content = re.sub(r'#define MAX_THREADS \d+', f"#define MAX_THREADS {p['MAX_THREADS']}", content)
    if 'BeamSearchWidth' in content:
        content = re.sub(r'const int BeamSearchWidth = \d+;', f"const int BeamSearchWidth = {p.get('BeamSearchWidth', p['K_STATE'])};", content)
    return content


def materialize_source(program_name, mode, p, paths):
    if program_name not in COMMON_PROGRAM_SOURCES:
        supported = ', '.join(sorted(COMMON_PROGRAM_SOURCES))
        raise ValueError(f'unsupported program {program_name!r}; supported programs: {supported}')

    source_path = paths['common_path'] / COMMON_PROGRAM_SOURCES[program_name]
    content = source_path.read_text(encoding='utf-8')
    content = replace_common_macros(content, mode, p, paths['data_path'])

    modified_name = f'{program_name}_modified'
    modified_source = paths['modified_path'] / f'{modified_name}.c'
    modified_source.write_text(content, encoding='utf-8')
    return modified_name, modified_source


def compile_program(program_name, modified_name, modified_source, paths):
    output_path = paths['modified_path'] / modified_name
    compile_command = ['gcc', '-g', '-pthread', str(modified_source), '-o', str(output_path), '-lm']

    if 'SIEVE-BS' in program_name:
        pkg_config = subprocess.run(['pkg-config', '--cflags', '--libs', 'glib-2.0'], capture_output=True, text=True, check=True)
        pkg_flags = pkg_config.stdout.strip().split()
        o_index = compile_command.index('-o')
        for flag in reversed(pkg_flags):
            compile_command.insert(o_index, flag)

    compile_result = subprocess.run(compile_command, capture_output=True, text=True)
    if compile_result.returncode != 0:
        print(f"compile ERROR: {compile_result.stderr}")
        return None
    return output_path


def program_args(mode, p):
    if mode == 'real':
        return [real_b_file(p)]
    return []


def parse_int_list(output, label):
    match = re.search(rf'{label}: \[([\-\d\s]+)\]', output)
    if not match:
        return []
    return [int(x) for x in match.group(1).split() if x.strip()]


def parse_float_list(output, label):
    match = re.search(rf'{label}: \[([\-\d.\s]+)\]', output)
    if not match:
        return []
    return [float(x) for x in match.group(1).split() if x.strip()]


def csv_list(values):
    if not values:
        return None
    return ' '.join(str(value) for value in values)


def parse_output(output):
    time_match = re.search(r'time: ([\d.]+)', output)
    memory_match = re.search(r'memory: (\d+)', output)
    path_match = re.search(r'path: \[([\-\d\s]+)\]', output)
    rss_match = re.search(r'Max RSS memory:\s*(\d+)\s*KB', output)
    first_time_match = re.search(r'Fime: ([\d.]+)', output)

    if not time_match or not memory_match:
        raise RuntimeError('missing time or memory in program output')

    output_path = None
    if path_match:
        output_path = [int(x) for x in path_match.group(1).split() if x.strip()]

    def optional_int(label):
        match = re.search(rf'{label}: (\d+)', output)
        return int(match.group(1)) if match else None

    def optional_float(label):
        match = re.search(rf'{label}: ([\d.]+)', output)
        return float(match.group(1)) if match else None

    return {
        'time': time_match.group(1),
        'memory': memory_match.group(1),
        'path': output_path,
        'rss': int(rss_match.group(1)) if rss_match else None,
        'first_time': first_time_match.group(1) if first_time_match else 0,
        'boundary_total': optional_int('boundary_total'),
        'boundary_converged': optional_int('boundary_converged'),
        'boundary_fallback': optional_int('boundary_fallback'),
        'avg_lookahead_used': optional_float('avg_lookahead_used'),
        'max_lookahead_used': optional_int('max_lookahead_used'),
        'boundary_targets': parse_int_list(output, 'boundary_targets'),
        'boundary_answers': parse_int_list(output, 'boundary_answers'),
        'task_stage_time': optional_float('task_stage_time'),
        'tasks_per_thread': parse_int_list(output, 'tasks_per_thread'),
        'steal_attempts': optional_int('steal_attempts'),
        'steal_successes': optional_int('steal_successes'),
        'idle_loops': optional_int('idle_loops'),
        'active_time_per_thread': parse_float_list(output, 'active_time_per_thread'),
    }


def run_c(program_name, mode, p, writer=None, csv_file=None, base_answer=None, base=False):
    paths = build_paths(mode)
    modified_name, modified_source = materialize_source(program_name, mode, p, paths)
    executable = compile_program(program_name, modified_name, modified_source, paths)
    if executable is None:
        return None

    cmd = ['/usr/bin/time', '-v', str(executable)] + program_args(mode, p)
    run_result = subprocess.run(cmd, capture_output=True, text=True)
    if run_result.returncode != 0:
        print(f"run ERROR: {run_result.stderr}")
        return None

    parsed = parse_output(run_result.stdout)
    output_path = parsed['path']

    if base:
        return output_path
    if output_path is None:
        print('[Run] Error: path_match None')
        sys.exit(1)
    if len(output_path) != p['obserRouteLEN']:
        print(f"[Run] Error: outputPath len Fault {len(output_path)}")
        sys.exit(1)
    if base_answer is not None and len(output_path) != len(base_answer):
        print(f"[Run] Error: outputPath len not equal base_answer {len(output_path)}")
        sys.exit(1)

    acc_rate = None
    boundary_accuracy = None
    if base_answer is not None:
        acc_rate = sum(1 for i in range(p['obserRouteLEN']) if base_answer[i] == output_path[i]) / p['obserRouteLEN']
        boundary_pairs = list(zip(parsed['boundary_targets'], parsed['boundary_answers']))
        boundary_pairs = [(target, answer) for target, answer in boundary_pairs if 0 <= target < len(base_answer)]
        if boundary_pairs:
            boundary_accuracy = sum(1 for target, answer in boundary_pairs if base_answer[target] == answer) / len(boundary_pairs)

    if writer is not None:
        type_str = p['type']
        if mode == 'real':
            type_str = f"{p['type']}_{p.get('n_idx', 1)}"
        row = [
            datetime.now().strftime('%m-%d %H:%M:%S'),
            p['K_STATE'],
            p.get('T_STATE') or p['obserRouteLEN'],
            p['obserRouteLEN'],
            f"{p['pA']:.3f}",
            f"{p['pB']:.3f}",
            p.get('MAX_THREADS', 'N/A'),
            type_str,
            p.get('BeamSearchWidth', 'N/A'),
            parsed['time'],
            parsed['memory'],
            parsed['rss'],
            acc_rate,
            parsed['first_time'],
            parsed['boundary_total'],
            parsed['boundary_converged'],
            parsed['boundary_fallback'],
            parsed['avg_lookahead_used'],
            parsed['max_lookahead_used'],
            boundary_accuracy,
            parsed['task_stage_time'],
            csv_list(parsed['tasks_per_thread']),
            parsed['steal_attempts'],
            parsed['steal_successes'],
            parsed['idle_loops'],
            csv_list(parsed['active_time_per_thread']),
            ' '.join(map(str, output_path)),
        ]
        writer.writerow(row)
        csv_file.flush()

    return output_path


def csv_header():
    return [
        'timestamp', 'K_STATE', 'T_STATE', 'obserRouteLEN', 'probA', 'probB',
        'MAX_THREADS', 'type', 'BeamSearchWidth', 'time', 'memory', 'RSSmemory',
        'accuracy', 'firsttime', 'boundary_total', 'boundary_converged',
        'boundary_fallback', 'avg_lookahead_used', 'max_lookahead_used',
        'boundary_accuracy', 'task_stage_time', 'tasks_per_thread',
        'steal_attempts', 'steal_successes', 'idle_loops',
        'active_time_per_thread', 'output',
    ]


def csv_header_matches(csv_filename):
    if not csv_filename.exists():
        return False
    with csv_filename.open('r', encoding='utf-8', newline='') as csv_file:
        reader = csv.reader(csv_file)
        try:
            return next(reader) == csv_header()
        except StopIteration:
            return False


def run_one_parameter(mode, p, programs):
    paths = build_paths(mode)
    check_and_generate_data(mode, p, paths['data_path'])

    n_total = p.get('N', 1) if mode == 'real' else 1
    for n_idx in range(1, n_total + 1):
        p_curr = copy.deepcopy(p)
        if mode == 'real':
            p_curr['n_idx'] = n_idx

        base_answer = run_c('vanilla Viterbi', mode, p_curr, base=True)
        if base_answer is None or len(base_answer) != p_curr['obserRouteLEN']:
            print('base ERROR')
            return
        if any(a < 0 for a in base_answer):
            print('base ERROR ele <= 0')
            return

        for program_name in programs:
            csv_filename = paths['result_path'] / f'{program_name}_result.csv'
            header_ok = csv_header_matches(csv_filename)
            with csv_filename.open('a', encoding='utf-8', newline='') as csv_file:
                writer = csv.writer(csv_file)
                if not header_ok:
                    writer.writerow(csv_header())
                run_c(program_name, mode, p_curr, writer, csv_file, base_answer)


PARAMETER_FIELDS = [
    'K_STATE',
    'T_STATE',
    'obserRouteLEN',
    'pA',
    'pB',
    'MAX_THREADS',
    'BeamSearchWidth',
    'type',
    'seed',
    'sample_mode',
    'N',
    'force_generate',
]

RUN_CONFIGS = {
    'simu': {
        'programs': FORMAL_ALL_PROGRAMS,
        'base_parameter': {
            'K_STATE': 32,
            'T_STATE': 50,
            'obserRouteLEN': 512,
            'pA': 0.253,
            'pB': 1,
            'MAX_THREADS': 12,
            'BeamSearchWidth': 32,
            'type': 'rand',
            'seed': 26,
            'sample_mode': None,
            'N': 1,
            'force_generate': False,
        },
        'sweeps': {
            'K_STATE': [32, 64, 128, 256, 512, 1024, 2048],
            'obserRouteLEN': [32, 64, 128, 256, 512, 1024, 2048, 4096],
            'MAX_THREADS': [1, 4, 8, 16, 32],
            'fixed_K_for_T_sweep': 512,
            'fixed_T_for_K_sweep': 512,
        },
    },
    'real': {
        'programs': FORMAL_ALL_PROGRAMS,
        'base_parameter': {
            'K_STATE': 32,
            'T_STATE': None,
            'obserRouteLEN': 512,
            'pA': 0.253,
            'pB': 1,
            'MAX_THREADS': 12,
            'BeamSearchWidth': 32,
            'type': 'real',
            'seed': 26,
            'sample_mode': 'connected',
            'N': 10,
            'force_generate': False,
        },
        'sweeps': {
            'K_STATE': [32, 64, 128, 256, 512, 1024, 2048],
            'obserRouteLEN': [32, 64, 128, 256, 512, 1024, 2048, 4096],
            'MAX_THREADS': [1, 4, 8, 16, 32],
            'fixed_K_for_T_sweep': 512,
            'fixed_T_for_K_sweep': 512,
        },
    },
}


def normalized_parameter(parameter, mode):
    normalized = {field: parameter.get(field) for field in PARAMETER_FIELDS}
    if mode == 'real':
        normalized['T_STATE'] = normalized['obserRouteLEN']
    elif normalized['T_STATE'] is None:
        normalized['T_STATE'] = 50
    if normalized['BeamSearchWidth'] is None:
        normalized['BeamSearchWidth'] = normalized['K_STATE']
    if normalized['N'] is None:
        normalized['N'] = 1
    return normalized


def build_default_parameters(mode, config):
    base_parameter = config['base_parameter']
    sweeps = config['sweeps']
    parameters = []
    thread_values = sweeps['MAX_THREADS']

    for k in sweeps['K_STATE']:
        for threads in thread_values:
            p = normalized_parameter(copy.deepcopy(base_parameter), mode)
            p['K_STATE'] = k
            p['obserRouteLEN'] = sweeps['fixed_T_for_K_sweep']
            p['BeamSearchWidth'] = k
            p['MAX_THREADS'] = threads
            if p['obserRouteLEN'] < p['MAX_THREADS'] * 2:
                continue
            parameters.append(p)

    for obs_len in sweeps['obserRouteLEN']:
        for threads in thread_values:
            p = normalized_parameter(copy.deepcopy(base_parameter), mode)
            p['K_STATE'] = sweeps['fixed_K_for_T_sweep']
            p['obserRouteLEN'] = obs_len
            p['BeamSearchWidth'] = p['K_STATE']
            p['MAX_THREADS'] = threads
            if p['obserRouteLEN'] < p['MAX_THREADS'] * 2:
                continue
            parameters.append(p)

    return parameters


def run_experiments(mode, config=None, programs=None, parameters=None):
    if config is None:
        config = RUN_CONFIGS[mode]
    if programs is None:
        programs = config['programs']
    paths = build_paths(mode)
    ensure_dir(paths['result_path'])
    ensure_dir(paths['modified_path'])
    ensure_dir(paths['data_path'])

    if parameters is None:
        parameters = build_default_parameters(mode, config)

    for p in parameters:
        run_one_parameter(mode, normalized_parameter(p, mode), programs)


def parse_programs(raw):
    if raw == 'all':
        return FORMAL_ALL_PROGRAMS
    if raw == 'flash':
        return FORMAL_FLASH_PROGRAMS
    if raw == 'bs':
        return FORMAL_BS_PROGRAMS
    return [item.strip() for item in raw.split(',') if item.strip()]


def selected_modes(mode):
    if mode == 'both':
        return ['simu', 'real']
    return [mode]


def main(argv=None):
    import argparse

    parser = argparse.ArgumentParser(description='Unified FLASH real/simu experiment runner.')
    parser.add_argument('--mode', choices=['simu', 'real', 'both'], default='both')
    parser.add_argument('--programs', default='all', help='all, flash, bs, or comma-separated program names.')
    parser.add_argument('--smoke', action='store_true', help='Run a tiny built-in smoke set instead of full sweeps.')
    parser.add_argument('--force-generate', action='store_true', help='Regenerate input data even if files exist.')
    args = parser.parse_args(argv)

    programs = parse_programs(args.programs)
    for mode in selected_modes(args.mode):
        config = copy.deepcopy(RUN_CONFIGS[mode])
        config['base_parameter']['force_generate'] = args.force_generate
        parameters = None
        if args.smoke:
            p = normalized_parameter(copy.deepcopy(config['base_parameter']), mode)
            if mode == 'simu':
                p.update({'K_STATE': 32, 'obserRouteLEN': 512, 'BeamSearchWidth': 32, 'MAX_THREADS': 4, 'N': 1})
            else:
                p.update({'K_STATE': 512, 'obserRouteLEN': 32, 'BeamSearchWidth': 512, 'MAX_THREADS': 4, 'N': 2})
            parameters = [p]
        run_experiments(mode, config, programs, parameters)


if __name__ == '__main__':
    main()
