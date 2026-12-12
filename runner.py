import argparse
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'src'
PROGRAMS = {
    'vanilla': 'baseline/vanilla Viterbi.c',
    'checkpoint': 'baseline/checkpoint Viterbi.c',
    'sieve-mp': 'baseline/SIEVE-Mp.c',
    'sieve-bs': 'baseline/SIEVE-BS.c',
    'sieve-bs-mp': 'baseline/SIEVE-BS-Mp.c',
    'flash': 'baseline/FLASH-Base.c',
    'flash-bs': 'baseline/FLASH-BS-Base.c',
    'flash-cet': 'program/ablation/FLASH-Viterbi-CET.c',
    'flash-cet-cgpi': 'program/ablation/FLASH-Viterbi-CET-CGPI.c',
    'flash-bs-cet': 'program/ablation/FLASH-BS-Viterbi-CET.c',
    'flash-bs-cet-cgpi': 'program/ablation/FLASH-BS-Viterbi-CET-CGPI.c',
    'flash-plus': 'program/FLASH-Viterbi-Plus.c',
    'flash-plus-bs': 'program/FLASH-BS-Viterbi-Plus.c',
}

def configurable_defines():
    names = set()
    for path in SRC.rglob('*'):
        if path.suffix not in ('.c', '.h'):
            continue
        scope = []
        for line in path.read_text(encoding='utf-8').splitlines():
            condition = re.match(r'^\s*#(if|ifdef|ifndef)\b\s*(\w+)?', line)
            if condition:
                scope.append(condition[2] if condition[1] == 'ifndef' else None)
            elif re.match(r'^\s*#endif\b', line):
                scope.pop()
            else:
                definition = re.match(r'^\s*#define[ \t]+(\w+)[ \t]+\S', line)
                if definition and definition[1] in scope:
                    names.add(definition[1])
    return names - {'REAL_A_FILENAME', 'REAL_PI_FILENAME',
                    'A_LAYOUT_BEAM_WIDTH', 'CONVERGENT_SPARSE_A_STORE'}

CONFIGURABLE_DEFINES = configurable_defines()

def read_config(path):
    cfg = json.loads(path.read_text(encoding='utf-8'))
    inp = cfg['input']
    if inp['mode'] not in ('simu', 'real'):
        raise ValueError('input.mode must be simu or real')
    for key in ['K', 'T'] + (['symbols'] if inp['mode'] == 'simu' else []):
        if type(inp[key]) is not int or inp[key] < 1:
            raise ValueError(f'input.{key} must be a positive integer')
    if inp['mode'] == 'simu' and not re.fullmatch(r'[\w.-]+', inp['suffix']):
        raise ValueError('input.suffix must be a plain filename suffix')
    if not cfg['runs']:
        raise ValueError('runs must contain at least one program')
    for run in cfg['runs']:
        if run['program'] not in PROGRAMS:
            raise ValueError(f"unknown program: {run['program']}")
        if type(run.get('threads', 1)) is not int or run.get('threads', 1) < 1:
            raise ValueError('threads must be a positive integer')
        beam = run.get('beam_width', cfg.get('beam_width', inp['K']))
        if type(beam) is not int or not 1 <= beam <= inp['K']:
            raise ValueError('beam_width must be an integer in [1, K]')
    return cfg

def input_view(cfg, config_path, output, require_files):

    inp = cfg['input']
    folder = (config_path.parent / inp['directory']).resolve()
    real_names = {key: inp.get('files', {}).get(key, key + '.txt') for key in ['A', 'B', 'Pi']}
    names = ([f'{key}_{inp["suffix"]}.txt' for key in ['A', 'B', 'Pi', 'ob']]
             if inp['mode'] == 'simu' else list(real_names.values()))
    missing = [str(folder / n) for n in names if not (folder / n).is_file()]
    if require_files and missing:
        raise ValueError('missing input files:\n' + '\n'.join(missing))
    if inp['mode'] == 'simu':
        return folder, []
    view = output / 'input_view'
    view.mkdir(parents=True, exist_ok=True)
    k, t = inp['K'], inp['T']
    aliases = {f'A_{k}.txt': real_names['A'], f'Pi_{k}.txt': real_names['Pi'],
               f'B_{k}_{t}_1.txt': real_names['B'], 'A.txt': real_names['A'], 'Pi.txt': real_names['Pi']}
    for alias, original in aliases.items():
        link = view / alias
        if link.is_symlink():
            link.unlink()
        elif link.exists():
            raise ValueError(f'refusing to replace non-symlink input view: {link}')
        link.symlink_to(folder / original)
    return view, [f'B_{k}_{t}_1.txt']

def compile_program(cfg, run, folder, data_dir):

    inp = cfg['input']
    beam = run.get('beam_width', cfg.get('beam_width', inp['K']))
    defines = dict(cfg.get('defines', {}), **run.get('defines', {}))
    reserved = {'K_STATE', 'T_STATE', 'obserRouteLEN', 'MAX_THREADS',
                'BEAM_SEARCH_WIDTH', 'FLASH_DATA_MODE', 'DATA_PATH_LITERAL',
                'DATA_SUFFIX_LITERAL'}
    for name, value in defines.items():
        if name in reserved or name not in CONFIGURABLE_DEFINES or type(value) is not int:
            raise ValueError(f'invalid or unavailable integer feature define: {name}')
    defines.update(K_STATE=inp['K'], obserRouteLEN=inp['T'],
                   T_STATE=inp['T'] if inp['mode'] == 'real' else inp['symbols'],
                   FLASH_DATA_MODE=int(inp['mode'] == 'real'), MAX_THREADS=run.get('threads', 1),
                   BEAM_SEARCH_WIDTH=beam)
    text = (SRC / PROGRAMS[run['program']]).read_text(encoding='utf-8')

    text = re.sub(r'const int BeamSearchWidth = \d+;',
                  f'const int BeamSearchWidth = {beam};', text)
    source, exe = folder / 'program.c', folder / 'program'
    folder.mkdir(parents=True, exist_ok=True)
    source.write_text(text, encoding='utf-8')
    flags = [f'-D{k}={v}' for k, v in defines.items()]
    flags += ['-DDATA_PATH_LITERAL=' + json.dumps(str(data_dir) + os.sep),
              '-DDATA_SUFFIX_LITERAL=' + json.dumps(inp.get('suffix', 'demo'))]
    glib = shlex.split(subprocess.check_output(
        ['pkg-config', '--cflags', '--libs', 'glib-2.0'], text=True))\
        if run['program'] in ['sieve-bs', 'sieve-bs-mp'] else []
    cmd = ['gcc', '-std=c11', '-O3', '-DNDEBUG', '-pthread', '-I', str(SRC),
           '-I', str(SRC / 'program'), *flags, str(source), '-o', str(exe), *glib, '-lm']
    with (folder / 'compile.log').open('w') as log:
        result = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f'compilation failed; see {folder / "compile.log"}')
    return exe

def parse_native(text):
    fields = {}
    for line in text.splitlines():
        if ':' not in line:
            continue
        name, value = line.split(':', 1)
        name = re.sub(r'[^a-z0-9]+', '_', name.strip().lower()).strip('_')
        try:
            number = float(value.strip())
            fields[name] = number if math.isfinite(number) else value.strip()
        except ValueError:
            fields[name] = value.strip()
    return fields

def main():
    parser = argparse.ArgumentParser(description='Compile and run the selected decoders from a JSON configuration.')
    parser.add_argument('config', nargs='?', type=Path, default=ROOT / 'demo.json')
    parser.add_argument('--build-only', action='store_true')
    args = parser.parse_args()
    config_path = args.config.resolve()
    cfg = read_config(config_path)
    output = (config_path.parent / cfg.get('output_dir', 'output/demo')).resolve()
    output.mkdir(parents=True, exist_ok=True)
    data_dir, argv = input_view(cfg, config_path, output, not args.build_only)
    results = []
    for index, run in enumerate(cfg['runs']):
        label = f'{index:02d}-{run["program"]}-P{run.get("threads", 1)}'
        folder = output / label
        exe = compile_program(cfg, run, folder, data_dir)
        if args.build_only:
            print(f'Built {label}')
            continue
        with (folder / 'stdout.log').open('w') as stdout, (folder / 'stderr.log').open('w') as stderr:
            result = subprocess.run([str(exe), *argv], stdout=stdout, stderr=stderr,
                                    timeout=cfg.get('timeout_s'))
        fields = parse_native((folder / 'stdout.log').read_text(errors='replace'))
        row = dict(program=run['program'], threads=run.get('threads', 1), returncode=result.returncode,
                   time_s=fields.get('time')
                   if result.returncode == 0 else None,
                   memory_bytes=fields.get('memory') if result.returncode == 0 else None,
                   native=fields, stdout=str((folder / 'stdout.log').relative_to(output)),
                   stderr=str((folder / 'stderr.log').relative_to(output)))
        results.append(row)
        (output / 'summary.json').write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')
        print(f'{label}: exit={result.returncode}, time={row["time_s"]}, memory={row["memory_bytes"]}')
    return int(any(x['returncode'] != 0 for x in results))

if __name__ == '__main__':
    try:
        sys.exit(main())
    except (ValueError, KeyError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
        print(f'runner: {exc}', file=sys.stderr)
        sys.exit(1)
