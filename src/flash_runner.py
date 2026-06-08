import copy
import csv
import itertools
import json
import math
import os
import re
import subprocess
import sys
from datetime import datetime
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
PARAL_PROGRAM = 'FLASH-paral'
DEFAULT_TASK_CONFIG = PROJECT_ROOT / 'src' / 'flash_runner_tasks.json'
FORMAL_FLASH_PROGRAMS = ['FLASH-base', 'FLASH-opt', 'FLASH-nolock', 'FLASH-ws', 'FLASH-paral', 'FLASH-paral-unified']
FORMAL_BS_PROGRAMS = ['FLASH-BS-base', 'FLASH-BS-opt', 'FLASH-BS-nolock', 'FLASH-BS-ws', 'FLASH-BS-paral', 'FLASH-BS-paral-unified']
FORMAL_ALL_PROGRAMS = FORMAL_FLASH_PROGRAMS + FORMAL_BS_PROGRAMS
COMMON_PROGRAM_SOURCES = {
    'vanilla Viterbi': 'vanilla Viterbi.c',
    'FLASH-base': 'FLASH-base.c',
    'FLASH-opt': 'FLASH-opt.c',
    'FLASH-nolock': 'FLASH-nolock.c',
    'FLASH-ws': 'FLASH-ws.c',
    'FLASH-paral': 'FLASH-paral.c',
    'FLASH-paral-unified': 'FLASH-paral-unified.c',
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
    'FLASH-BS-paral-unified': 'FLASH-BS-paral-unified.c',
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


def log(message):
    print(message, flush=True)


def parameter_label(p):
    return (
        f"K={p.get('K_STATE')} T={p.get('obserRouteLEN')} "
        f"threads={p.get('MAX_THREADS')} type={p.get('type')} "
        f"n={p.get('n_idx', '-') }"
    )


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
    suffix = simu_suffix(p)
    required_prefixes = ['A', 'B', 'Pi', 'ob']
    files_missing = any(not (data_path / f'{prefix}_{suffix}.txt').exists() for prefix in required_prefixes)

    if not files_missing and not p.get('force_generate', False):
        return

    log(f"[Run] Generating simu data for suffix: {suffix} ...")
    if p.get('generator') == 'failure_case':
        generator_script = path_for('src', 'generator', 'failure_case_generator.py')
        cmd = [
            sys.executable, str(generator_script),
            '--scheme', p['type'],
            '-s', str(p['seed']),
            '-n', str(p.get('T_STATE', 50)),
            '-K', str(p['K_STATE']),
            '-T', str(p['obserRouteLEN']),
            '--threads', str(p.get('MAX_THREADS', 1)),
            '--warm-up', str(p.get('SW_WARM_UP', 5)),
            '--look-ahead', str(p.get('SW_LOOK_AHEAD', 5)),
            '--pA', str(p['pA']),
            '--pB', str(p['pB']),
        ]
        if p['type'] == 'periodic_switch':
            cmd.extend(['--clusters', str(p.get('clusters', 4))])
    else:
        generator_script = path_for('src', 'generator', 'rand_input_generator.py')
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
    log('[Run] Simu data generation complete.')


def check_and_generate_real_data(p, data_path):
    export_script = path_for('src', 'generator', 'real_input_generator.py')
    n_total = p.get('N', 10)
    files_missing = False

    if not (data_path / f"A_{p['K_STATE']}.txt").exists() or not (data_path / f"Pi_{p['K_STATE']}.txt").exists():
        files_missing = True
    for i in range(1, n_total + 1):
        if not (data_path / f"B_{p['K_STATE']}_{p['obserRouteLEN']}_{i}.txt").exists():
            files_missing = True
            break

    if not files_missing and not p.get('force_generate', False):
        return

    log(f"[Run] Generating real data: K={p['K_STATE']}, T={p['obserRouteLEN']}, N={n_total} ...")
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
    log('[Run] Real data generation complete.')


def check_and_generate_data(mode, p, data_path):
    if mode == 'real':
        check_and_generate_real_data(p, data_path)
    else:
        check_and_generate_simu_data(p, data_path)


def replace_common_macros(content, mode, p, data_path):
    data_mode = 'FLASH_DATA_MODE_REAL' if mode == 'real' else 'FLASH_DATA_MODE_SIMU'
    t_state = p['obserRouteLEN'] if mode == 'real' else p.get('T_STATE', 50)
    sw_size = int(math.log(p['K_STATE'], 2) + 1) * 5
    sw_warm_up = p.get('SW_WARM_UP')
    sw_look_ahead = p.get('SW_LOOK_AHEAD')
    if sw_warm_up is None:
        sw_warm_up = sw_size
    if sw_look_ahead is None:
        sw_look_ahead = sw_size
    suffix = simu_suffix(p)
    data_path_literal = str(data_path) + os.sep

    replacements = [
        (r'#define FLASH_DATA_MODE FLASH_DATA_MODE_\w+', f'#define FLASH_DATA_MODE {data_mode}'),
        (r'#define K_STATE \d+', f"#define K_STATE {p['K_STATE']}"),
        (r'#define T_STATE \d+', f'#define T_STATE {t_state}'),
        (r'#define obserRouteLEN \d+', f"#define obserRouteLEN {p['obserRouteLEN']}"),
        (r'#define MAX_THREADS \d+', f"#define MAX_THREADS {p['MAX_THREADS']}"),
        (r'#define SW_WARM_UP \d+', f'#define SW_WARM_UP {sw_warm_up}'),
        (r'#define SW_LOOK_AHEAD \d+', f'#define SW_LOOK_AHEAD {sw_look_ahead}'),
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
    if mode == 'real':
        content = content.replace('InitElement(vit, "Pi", "Pi.txt");', f'InitElement(vit, "Pi", "Pi_{p["K_STATE"]}.txt");')
        content = content.replace('InitElement(vit, "A", "A.txt");', f'InitElement(vit, "A", "A_{p["K_STATE"]}.txt");')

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
        log(f"compile ERROR for {program_name}: {compile_result.stderr}")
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
    time_match = re.search(r'^time:\s*([\d.]+)', output, re.MULTILINE)
    memory_match = re.search(r'^memory:\s*(\d+)', output, re.MULTILINE)
    path_match = re.search(r'^path: \[([\-\d\s]+)\]', output, re.MULTILINE)
    rss_match = re.search(r'Max RSS memory:\s*(\d+)\s*KB', output)
    first_time_match = re.search(r'^Fime:\s*([\d.]+)', output, re.MULTILINE)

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
        'boundary_ready_order': parse_int_list(output, 'boundary_ready_order'),
        'segments_enqueued': optional_int('segments_enqueued'),
        'connect_successes': optional_int('connect_successes'),
        'connect_failures': optional_int('connect_failures'),
        'repair_tasks': optional_int('repair_tasks'),
        'merged_segments': optional_int('merged_segments'),
        'task_stage_time': optional_float('task_stage_time'),
        'tasks_per_thread': parse_int_list(output, 'tasks_per_thread'),
        'steal_attempts': optional_int('steal_attempts'),
        'steal_successes': optional_int('steal_successes'),
        'idle_loops': optional_int('idle_loops'),
        'active_time_per_thread': parse_float_list(output, 'active_time_per_thread'),
    }


def run_c(program_name, mode, p, writer=None, csv_file=None, base_answer=None, base=False, task_name=None, sweep_name=None):
    paths = build_paths(mode)
    modified_name, modified_source = materialize_source(program_name, mode, p, paths)
    executable = compile_program(program_name, modified_name, modified_source, paths)
    if executable is None:
        return None

    cmd = ['/usr/bin/time', '-v', str(executable)] + program_args(mode, p)
    run_result = subprocess.run(cmd, capture_output=True, text=True)
    if run_result.returncode != 0:
        log(f"run ERROR for {program_name} ({mode}, {parameter_label(p)}): {run_result.stderr}")
        return None

    parsed = parse_output(run_result.stdout)
    output_path = parsed['path']

    if base:
        return output_path
    if output_path is None:
        log(f"[Run] Error: path_match None for {program_name} ({mode}, {parameter_label(p)})")
        sys.exit(1)
    if len(output_path) != p['obserRouteLEN']:
        log(f"[Run] Error: outputPath len Fault {len(output_path)} for {program_name} ({mode}, {parameter_label(p)})")
        sys.exit(1)
    if base_answer is not None and len(output_path) != len(base_answer):
        log(f"[Run] Error: outputPath len not equal base_answer {len(output_path)} for {program_name} ({mode}, {parameter_label(p)})")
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
            task_name or p.get('task_name') or 'manual',
            sweep_name or p.get('sweep_name') or 'manual',
            p['K_STATE'],
            p.get('T_STATE') or p['obserRouteLEN'],
            p['obserRouteLEN'],
            f"{p['pA']:.3f}",
            f"{p['pB']:.3f}",
            p.get('MAX_THREADS', 'N/A'),
            type_str,
            p.get('BeamSearchWidth', 'N/A'),
            p.get('SW_WARM_UP'),
            p.get('SW_LOOK_AHEAD'),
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
            csv_list(parsed['boundary_ready_order']),
            parsed['segments_enqueued'],
            parsed['connect_successes'],
            parsed['connect_failures'],
            parsed['repair_tasks'],
            parsed['merged_segments'],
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
        'timestamp', 'task_name', 'sweep_name', 'K_STATE', 'T_STATE', 'obserRouteLEN', 'probA', 'probB',
        'MAX_THREADS', 'type', 'BeamSearchWidth', 'SW_WARM_UP', 'SW_LOOK_AHEAD',
        'time', 'memory', 'RSSmemory',
        'accuracy', 'firsttime', 'boundary_total', 'boundary_converged',
        'boundary_fallback', 'avg_lookahead_used', 'max_lookahead_used',
        'boundary_accuracy', 'boundary_ready_order', 'segments_enqueued',
        'connect_successes', 'connect_failures', 'repair_tasks',
        'merged_segments', 'task_stage_time', 'tasks_per_thread',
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


def archive_result_file(csv_filename, reason):
    if not csv_filename.exists() or csv_filename.stat().st_size == 0:
        return
    archive_dir = csv_filename.parent / 'archive'
    ensure_dir(archive_dir)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    archive_path = archive_dir / f'{csv_filename.stem}_{stamp}{csv_filename.suffix}'
    csv_filename.replace(archive_path)
    log(f'[Run] Archived old result file {csv_filename} -> {archive_path} ({reason})')


def result_file_needs_archive(csv_filename, program_name):
    if not csv_filename.exists() or csv_filename.stat().st_size == 0:
        return False, None
    with csv_filename.open('r', encoding='utf-8', newline='') as csv_file:
        rows = [row for row in csv.reader(csv_file) if row]
    if not rows:
        return False, None

    header_rows = [i for i, row in enumerate(rows) if row and row[0] == 'timestamp']
    if len(header_rows) != 1:
        return True, f'{len(header_rows)} header rows'
    header = rows[header_rows[0]]
    if header != csv_header():
        return True, 'header schema mismatch'

    index = {name: i for i, name in enumerate(header)}
    for row in rows[header_rows[0] + 1:]:
        if row and row[0] == 'timestamp':
            return True, 'embedded header row'
        if len(row) != len(header):
            return True, f'bad row width {len(row)} != {len(header)}'
        try:
            total_time = float(row[index['time']]) if row[index['time']] else 0.0
            first_time = float(row[index['firsttime']]) if row[index['firsttime']] else 0.0
            task_time = float(row[index['task_stage_time']]) if row[index['task_stage_time']] else 0.0
        except (KeyError, ValueError):
            continue
        if task_time > 1e-9 and total_time + 1e-9 < task_time:
            return True, 'time smaller than task_stage_time, likely old parser bug'
        if program_name in (PARAL_PROGRAM, 'FLASH-BS-paral') and task_time > 1e-9 and abs(total_time - first_time) < 1e-9:
            return True, 'time equals firsttime for paral, likely old parser bug'
    return False, None


BS_BEAM_RATIOS = (1.0, 0.5, 0.25, 0.125)


def is_bs_program(program_name):
    return program_name.startswith('FLASH-BS') or program_name.startswith('FLASH_BS')


def beam_widths_for_k(k_state):
    widths = []
    for ratio in BS_BEAM_RATIOS:
        width = max(1, int(round(k_state * ratio)))
        if width > k_state:
            width = k_state
        if width not in widths:
            widths.append(width)
    return widths


def program_parameter_variants(program_name, p):
    if not is_bs_program(program_name):
        return [p]
    configured_widths = p.get('BeamSearchWidths')
    widths = configured_widths if configured_widths is not None else beam_widths_for_k(p['K_STATE'])
    if not isinstance(widths, list):
        widths = [widths]
    variants = []
    for width in widths:
        p_variant = copy.deepcopy(p)
        p_variant['BeamSearchWidth'] = width
        variants.append(p_variant)
    return variants


def run_one_parameter(mode, p, programs, task_name=None, sweep_name=None):
    paths = build_paths(mode)
    check_and_generate_data(mode, p, paths['data_path'])

    n_total = p.get('N', 1) if mode == 'real' else 1
    for n_idx in range(1, n_total + 1):
        p_curr = copy.deepcopy(p)
        if mode == 'real':
            p_curr['n_idx'] = n_idx

        log(f"[Run] Base start mode={mode} {parameter_label(p_curr)}")
        base_answer = run_c('vanilla Viterbi', mode, p_curr, base=True, task_name=task_name, sweep_name=sweep_name)
        if base_answer is None or len(base_answer) != p_curr['obserRouteLEN']:
            log(f"base ERROR ({mode}, {parameter_label(p_curr)})")
            return
        if any(a < 0 for a in base_answer):
            log(f"base ERROR ele <= 0 ({mode}, {parameter_label(p_curr)})")
            return

        for program_name in programs:
            csv_filename = paths['result_path'] / f'{program_name}_result.csv'
            needs_archive, archive_reason = result_file_needs_archive(csv_filename, program_name)
            if needs_archive:
                archive_result_file(csv_filename, archive_reason)
            header_ok = csv_header_matches(csv_filename)
            with csv_filename.open('a', encoding='utf-8', newline='') as csv_file:
                writer = csv.writer(csv_file)
                if not header_ok:
                    writer.writerow(csv_header())
                for p_program in program_parameter_variants(program_name, p_curr):
                    log(f"[Run] Program start {program_name} mode={mode} {parameter_label(p_program)} beam={p_program.get('BeamSearchWidth')}")
                    result = run_c(program_name, mode, p_program, writer, csv_file, base_answer, task_name=task_name, sweep_name=sweep_name)
                    if result is None:
                        log(f"[Run] Program failed {program_name} mode={mode} {parameter_label(p_program)} beam={p_program.get('BeamSearchWidth')}")
                    else:
                        log(f"[Run] Program done {program_name} mode={mode} {parameter_label(p_program)} beam={p_program.get('BeamSearchWidth')}")


PARAMETER_FIELDS = [
    'K_STATE',
    'T_STATE',
    'obserRouteLEN',
    'pA',
    'pB',
    'MAX_THREADS',
    'BeamSearchWidth',
    'BeamSearchWidths',
    'SW_WARM_UP',
    'SW_LOOK_AHEAD',
    'type',
    'seed',
    'sample_mode',
    'N',
    'force_generate',
    'task_name',
    'sweep_name',
    'generator',
    'clusters',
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


def resolve_programs(raw):
    if raw is None:
        return None
    if isinstance(raw, str):
        return parse_programs(raw)
    if isinstance(raw, list):
        programs = []
        for item in raw:
            programs.extend(parse_programs(item) if isinstance(item, str) else [item])
        return programs
    raise ValueError(f'programs must be a string or list, got {type(raw).__name__}')


def selected_modes_from_config(raw):
    if raw is None:
        return ['simu']
    if isinstance(raw, str):
        return selected_modes(raw)
    modes = []
    for mode in raw:
        modes.extend(selected_modes(mode))
    return modes


def merge_parameter(base, override):
    merged = copy.deepcopy(base)
    for key, value in (override or {}).items():
        merged[key] = value
    return merged


def expand_grid(base, grid, sweep_name=None):
    if not grid:
        return [copy.deepcopy(base)]
    keys = list(grid.keys())
    values = []
    for key in keys:
        raw_values = grid[key]
        if not isinstance(raw_values, list):
            raw_values = [raw_values]
        values.append(raw_values)

    parameters = []
    for combo in itertools.product(*values):
        p = copy.deepcopy(base)
        for key, value in zip(keys, combo):
            p[key] = value
        if sweep_name is not None:
            p['sweep_name'] = sweep_name
        parameters.append(p)
    return parameters


def expand_task_parameters(mode, task):
    mode_config = RUN_CONFIGS[mode]
    task_base = merge_parameter(mode_config['base_parameter'], task.get('base_parameter'))
    parameters = []

    for item in task.get('parameters', []):
        p = merge_parameter(task_base, item)
        p.setdefault('sweep_name', 'explicit')
        parameters.append(p)

    for sweep in task.get('sweeps', []):
        sweep_name = sweep.get('name', 'grid')
        sweep_base = merge_parameter(task_base, sweep.get('base_parameter'))
        parameters.extend(expand_grid(sweep_base, sweep.get('grid', {}), sweep_name=sweep_name))

    if task.get('use_default_sweeps', False):
        synthetic_config = copy.deepcopy(mode_config)
        synthetic_config['base_parameter'] = task_base
        parameters.extend(build_default_parameters(mode, synthetic_config))

    if not parameters:
        parameters = build_default_parameters(mode, mode_config)
        for p in parameters:
            p.setdefault('sweep_name', 'default_sweeps')

    return parameters


def load_task_config(config_path):
    path = Path(config_path)
    if not path.is_absolute():
        path = PROJECT_ROOT / path
    with path.open('r', encoding='utf-8') as config_file:
        config = json.load(config_file)
    if 'tasks' not in config or not isinstance(config['tasks'], dict):
        raise ValueError(f'{path} must contain a "tasks" object')
    return config, path


def select_task_names(config, requested):
    available = config['tasks']
    groups = config.get('task_groups', {})
    if not requested:
        requested = config.get('default_tasks') or list(available.keys())
    if isinstance(requested, str):
        requested = [requested]

    selected = []
    for chunk in requested:
        for name in (item.strip() for item in chunk.split(',') if item.strip()):
            expanded = groups.get(name, [name])
            for task_name in expanded:
                if task_name not in available:
                    supported = ', '.join(sorted(set(available) | set(groups)))
                    raise ValueError(f'unknown task {task_name!r}; supported tasks/groups: {supported}')
                if task_name not in selected:
                    selected.append(task_name)
    return selected


def apply_force_generate(parameters, force_generate):
    if not force_generate:
        return parameters
    patched = []
    for p in parameters:
        p_curr = copy.deepcopy(p)
        p_curr['force_generate'] = True
        patched.append(p_curr)
    return patched


def run_configured_tasks(config_path, requested_tasks, force_generate=False):
    task_config, resolved_path = load_task_config(config_path)
    task_names = select_task_names(task_config, requested_tasks)
    log(f"[Run] Loaded task config {resolved_path}")
    log(f"[Run] Selected tasks: {','.join(task_names)}")

    for task_name in task_names:
        task = task_config['tasks'][task_name]
        modes = selected_modes_from_config(task.get('mode', task.get('modes', 'simu')))
        log(f"[Run] Task start {task_name} modes={','.join(modes)}")
        for mode in modes:
            programs = resolve_programs(task.get('programs')) or RUN_CONFIGS[mode]['programs']
            parameters = expand_task_parameters(mode, task)
            parameters = apply_force_generate(parameters, force_generate)
            for p in parameters:
                p.setdefault('task_name', task_name)
            log(f"[Run] Task {task_name} mode={mode} programs={','.join(programs)} parameters={len(parameters)}")
            run_experiments(mode, RUN_CONFIGS[mode], programs, parameters, task_name=task_name)
        log(f"[Run] Task done {task_name}")


def run_experiments(mode, config=None, programs=None, parameters=None, task_name=None):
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

    log(f"[Run] Mode start {mode}: programs={','.join(programs)} parameters={len(parameters)}")
    for index, p in enumerate(parameters, start=1):
        p_norm = normalized_parameter(p, mode)
        log(f"[Run] Parameter {index}/{len(parameters)} mode={mode} {parameter_label(p_norm)}")
        run_one_parameter(mode, p_norm, programs, task_name=task_name or p_norm.get('task_name'), sweep_name=p_norm.get('sweep_name'))
    log(f"[Run] Mode done {mode}")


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
    parser.add_argument('--config', help=f'JSON task config path. Default task config: {DEFAULT_TASK_CONFIG}')
    parser.add_argument('--task', action='append', help='Task name from --config. Can be repeated or comma-separated.')
    args = parser.parse_args(argv)

    if args.config or args.task:
        config_path = args.config or DEFAULT_TASK_CONFIG
        log(f"[Run] Runner start config={config_path} tasks={args.task or 'default'}")
        run_configured_tasks(config_path, args.task, args.force_generate)
        log('[Run] Runner done')
        return

    programs = parse_programs(args.programs)
    log(f"[Run] Runner start mode={args.mode} programs={','.join(programs)} smoke={args.smoke}")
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
    log('[Run] Runner done')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f'[Run] FATAL: {exc!r}')
        raise
