import re, subprocess, os, csv, copy, sys, math
from datetime import datetime

base_path = './FLASH/src/program/simu/'
data_path = './FLASH/src/input/simu/'
result_path = './FLASH/src/result/simu/'
modified_path = './FLASH/src/program/simu/modified/'
file_names = ['FLASH_Viterbi_multithread_nolock','FLASH_Viterbi_multithread_opt','FLASH_BS_Viterbi_multithread_nolock','FLASH_BS_Viterbi_multithread_opt']

parameter = {
    'K_STATE': 32,
    'T_STATE': 50,
    'obserRouteLEN': 512,
    'pA': 0.253,
    'pB': 1,
    'MAX_THREADS': 12,
    'BeamSearchWidth': 32,
    'type': 'rand',
    'seed': 26
}

def check_and_generate_data(param):

    generator_script = './FLASH/src/generator/rand_input_generator.py'
    
    pA_str = f"{param['pA']:.3f}"
    pB_str = f"{param['pB']:.3f}"
    suffix = f"K{param['K_STATE']}_T{param['obserRouteLEN']}_pA{pA_str}_pB{pB_str}_s{param['seed']}_{param['type']}"
    
    required_prefixes = ['A', 'B', 'Pi', 'ob']
    files_missing = False
    
    for prefix in required_prefixes:
        file_name = f"{prefix}_{suffix}.txt"
        file_path = os.path.join(data_path, file_name)
        if not os.path.exists(file_path):
            print(f"[Run] Missing file: {file_path}")
            files_missing = True
            break

    if files_missing:
        print(f"[Run] Generating data for suffix: {suffix} ...")

        cmd = [
            sys.executable, generator_script,
            '-s', str(param['seed']),
            '-n', str(param['T_STATE']),
            '-K', str(param['K_STATE']),
            '-T', str(param['obserRouteLEN']),
            '-pA', str(param['pA']),
            '-pB', str(param['pB']),
            '--type', param['type']
        ]
            
        try:
            subprocess.run(cmd, check=True)
            print("[Run] Data generation complete.")
        except subprocess.CalledProcessError as e:
            print(f"[Run] Error: Data generation failed with code {e.returncode}")
            sys.exit(1)
        except FileNotFoundError:
            print(f"[Run] Error: Cannot find {generator_script}. Please check file path.")
            sys.exit(1)

def run_c(filename, p, writer, csv_file, base_answer = None, base = False):

    pA_str = f"{p['pA']:.3f}"
    pB_str = f"{p['pB']:.3f}"
    suffix = f"K{p['K_STATE']}_T{p['obserRouteLEN']}_pA{pA_str}_pB{pB_str}_s{p['seed']}_{p['type']}"

    with open(base_path + filename + '.c', 'r') as file:
        content = file.read()
    content = re.sub(r'#define K_STATE \d+', f"#define K_STATE {p['K_STATE']}", content)
    content = re.sub(r'#define T_STATE \d+', f"#define T_STATE {p['T_STATE']}", content)
    content = re.sub(r'#define obserRouteLEN \d+', f"#define obserRouteLEN {p['obserRouteLEN']}", content)
    content = re.sub(r'const char data_path\[\] = "[^"]*";', f'const char data_path[] = "{data_path}";', content)
    content = re.sub(r'(snprintf\(path, sizeof\(path\), "%s%s_)[^"]+(\.txt",)', rf'\1{suffix}\2', content)
    if 'multithread' in filename:
        content = re.sub(r'#define MAX_THREADS \d+', f"#define MAX_THREADS {p['MAX_THREADS']}", content)
    if 'BS' in filename:
        content = re.sub(r'const int BeamSearchWidth = \d+;', f"const int BeamSearchWidth = {p['BeamSearchWidth']};", content)
    if 'paral' in filename:
        sw_size = int(math.log(p['K_STATE'],2)+1)*5
        content = re.sub(r'#define SW_WARM_UP \d+', f"#define SW_WARM_UP {sw_size}", content)
        content = re.sub(r'#define SW_LOOK_AHEAD \d+', f"#define SW_LOOK_AHEAD {sw_size}", content)

    modified_filename = f'{filename}_modified'
    with open(modified_path + modified_filename + '.c', 'w') as file:
        file.write(content)

    compile_command = ['gcc', '-g', '-pthread', modified_path + modified_filename + '.c', '-o', modified_path + modified_filename, '-lm']#, '-Wl,-z,stack-size=268435456']
    if 'SIEVE-BS' in filename:
        pkg_config = subprocess.run(["pkg-config", "--cflags", "--libs", "glib-2.0"],capture_output=True, text=True, check=True)
        pkg_flags = pkg_config.stdout.strip().split()
        o_index = compile_command.index('-o')
        for flag in reversed(pkg_flags):
            compile_command.insert(o_index, flag)

    compile_result = subprocess.run(compile_command, capture_output=True, text=True)
    
    if compile_result.returncode != 0:
        print(f"compile ERROR: {compile_result.stderr}")
        return None
    
    # 限制 Arena 数量为 1，并关闭线程栈缓存
    cmd = ['/usr/bin/time', '-v', modified_path + modified_filename]
    run_result = subprocess.run(cmd, capture_output=True, text=True)
    
    if run_result.returncode != 0:
        print(f"run ERROR: {run_result.stderr}")
        return None
    
    output = run_result.stdout
    outputTime = re.search(r'time: ([\d.]+)', output).group(1)
    outputMemory = re.search(r'memory: (\d+)', output).group(1)
    path_match = re.search(r'path: \[([\-\d\s]+)\]', output)
    outputRSSmemory = re.search(r"Max RSS memory:\s*(\d+)\s*KB", output)
    outputFirstTime = re.search(r'Fime: ([\d.]+)', output)
    if outputFirstTime:
        outputFirstTime = outputFirstTime.group(1)
    else:
        outputFirstTime = 0
    if outputRSSmemory:
        outputRSSmemory = int(outputRSSmemory.group(1))
    if path_match:
        outputPath = [int(x) for x in path_match.group(1).split() if x.strip()]

    if base:
        return outputPath
    elif not path_match:
        print(f"[Run] Error: path_match {path_match}")
        sys.exit(1)
    
    if len(outputPath) != p['obserRouteLEN']:
        print(f"[Run] Error: ouputPath len Fault {len(outputPath)}")
        sys.exit(1)
    if len(outputPath) != len(base_answer):
        print(f"[Run] Error: ouputPath len not equal base_answer {len(outputPath)}")
        sys.exit(1)
    acc_rate = 0
    for i in range(p['obserRouteLEN']):
        if base_answer[i] == outputPath[i]:
            acc_rate += 1
    acc_rate = 1.0*acc_rate/p['obserRouteLEN']

    timestamp = datetime.now().strftime('%m-%d %H:%M:%S')
    outputPath_str = " ".join(map(str, outputPath))
    row = [timestamp,
        p['K_STATE'],
        p['T_STATE'],
        p['obserRouteLEN'],
        f"{p['pA']:.3f}",
        f"{p['pB']:.3f}",
        p.get('MAX_THREADS', 'N/A'),
        p['type'],
        p.get('BeamSearchWidth', 'N/A'),
        outputTime,
        outputMemory,
        outputRSSmemory,
        acc_rate,
        outputFirstTime,
        outputPath_str]
    writer.writerow(row)
    csv_file.flush()

def main():
    if not os.path.exists(result_path):
        os.makedirs(result_path)
    if not os.path.exists(modified_path):
        os.makedirs(modified_path)
    

    parameters = []
    # K Verify
    PeK = [32,64,128,256,512,1024,2048]
    PeT = [1,4,8,16,32]
    for k in PeK:
        for t in PeT:
            parameter['K_STATE'] = k
            parameter['obserRouteLEN'] = 512
            parameter['BeamSearchWidth'] = k
            parameter['MAX_THREADS'] = t
            if parameter['obserRouteLEN'] < parameter['MAX_THREADS']*2:
                continue
            parameters.append(copy.deepcopy(parameter))
            parameter['BeamSearchWidth'] = parameter['BeamSearchWidth']/2
            parameters.append(copy.deepcopy(parameter))

    # T Verify
    PeTT = [32,64,128,256,512,1024,2048,4096]
    PeT = [1,4,8,16,32]
    for tt in PeTT:
        for t in PeT:
            parameter['K_STATE'] = 512
            parameter['obserRouteLEN'] = tt
            parameter['BeamSearchWidth'] = 512
            parameter['MAX_THREADS'] = t
            if parameter['obserRouteLEN'] < parameter['MAX_THREADS']*2:
                continue
            parameters.append(copy.deepcopy(parameter))
            parameter['BeamSearchWidth'] = parameter['BeamSearchWidth']/2
            parameters.append(copy.deepcopy(parameter))

    for p in parameters:
        check_and_generate_data(p)
        base_answer = run_c('vanilla Viterbi',p,None,None,None,True)
        if len(base_answer) != p['obserRouteLEN']:
            print("base ERROR")
            return
        for a in base_answer:
            if a < 0:
                print(base_answer)
                print("base ERROR ele <= 0")
                return
        for filename in file_names:
            csv_filename = f"{filename}_result"
            file_exists = os.path.exists(result_path + csv_filename + '.csv')
            with open(result_path + csv_filename + '.csv', 'a', encoding='utf-8', newline='') as csv_file:
                writer = csv.writer(csv_file)
                if not file_exists:
                    writer.writerow(['timestamp', 'K_STATE', 'T_STATE', 'obserRouteLEN', 'probA','probB', 'MAX_THREADS', 'type', 'BeamSearchWidth', 'time', 'memory', 'RSSmemory', 'accuracy', 'firsttime', 'output'])
                run_c(filename,p,writer,csv_file,base_answer)

if __name__ == "__main__":
    main()
    # nohup python ./FLASH/src/simu_runner.py > output.log 2>&1 &
    # tail -f output.log