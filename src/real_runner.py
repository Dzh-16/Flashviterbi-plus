import re, subprocess, os, csv, copy, sys, math, shutil
from datetime import datetime

base_path = './FLASH/src/program/real/'
data_path = './FLASH/src/input/real/'
result_path = './FLASH/src/result/real/'
modified_path = './FLASH/src/program/real/modified/'
file_names = ['FLASH_Viterbi_multithread_paral']

parameter = {
    'K_STATE': 32,
    'obserRouteLEN': 512,
    'pA': 0.253,
    'pB': 1,
    'MAX_THREADS': 12,
    'BeamSearchWidth': 32,
    'type': 'real', # 修改此处以切换 'real' 还是 'rand'
    'seed': 26,
    'sample_mode': 'connected',
    'N': 10         # 针对真实数据，新增测试序列的数量参数
}

def get_B(p):
    """根据数据类型统一管理文件后缀"""
    n_idx = p.get('n_idx', 1)
    return f"B_{p['K_STATE']}_{p['obserRouteLEN']}_{n_idx}.txt"

def check_and_generate_data(param):
    if param['type'] == 'real':
        # 调用前一次编写的真实数据提取脚本
        export_script = './FLASH/src/generator/real_input_generator.py'
        
        files_missing = False
        if not os.path.exists(os.path.join(data_path, 'A.txt')): files_missing = True
        if not os.path.exists(os.path.join(data_path, 'Pi.txt')): files_missing = True
        for i in range(1, param.get('N', 10) + 1):
            if not os.path.exists(os.path.join(data_path, f"B_{param['K_STATE']}_{param['obserRouteLEN']}_{i}.txt")):
                files_missing = True
                break
        
        files_missing = True
        if files_missing:
            print(f"[Run] Generating real data: K={param['K_STATE']}, T={param['obserRouteLEN']}, N={param.get('N', 10)} ...")
            cmd = [
                sys.executable, export_script,
                data_path,
                './FLASH/data/test/test.scp',
                './FLASH/src/generator/hmmdefs_tri',
                '--K', str(param['K_STATE']),
                '--T', str(param['obserRouteLEN']),
                '--N', str(param.get('N', 10)),
                '--sample-mode', param.get('sample_mode', 'connected'),
                '--seed', str(param.get('seed', 26))
            ]
            try:
                subprocess.run(cmd, check=True)
                print("[Run] Real data generation complete.")
            except subprocess.CalledProcessError as e:
                print(f"[Run] Error: Real data generation failed with code {e.returncode}")
                sys.exit(1)

def run_c(filename, p, writer, csv_file, base_answer = None, base = False):

    with open(base_path + filename + '.c', 'r') as file:
        content = file.read()
    content = re.sub(r'#define K_STATE \d+', f"#define K_STATE {p['K_STATE']}", content)
    content = re.sub(r'#define T_FRAME \d+', f"#define T_FRAME {p['obserRouteLEN']}", content)
    content = re.sub(r'const char data_path\[\] = "[^"]*";', f'const char data_path[] = "{data_path}";', content)
    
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

    compile_command = ['gcc', '-g', '-pthread', modified_path + modified_filename + '.c', '-o', modified_path + modified_filename, '-lm']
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
    
    cmd = ['/usr/bin/time', '-v', modified_path + modified_filename, get_B(p)]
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
    
    outputFirstTime = outputFirstTime.group(1) if outputFirstTime else 0
    if outputRSSmemory: outputRSSmemory = int(outputRSSmemory.group(1))
    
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
        
    acc_rate = sum(1 for i in range(p['obserRouteLEN']) if base_answer[i] == outputPath[i]) / p['obserRouteLEN']

    timestamp = datetime.now().strftime('%m-%d %H:%M:%S')
    outputPath_str = " ".join(map(str, outputPath))
    
    # 若为 real 则将 n_idx 与 type 组合写入以作区分 (如 real_1, real_2...)
    type_str = f"{p['type']}_{p['n_idx']}" if p['type'] == 'real' else p['type']
    
    row = [timestamp,
        p['K_STATE'],
        p['obserRouteLEN'],
        f"{p['pA']:.3f}",
        f"{p['pB']:.3f}",
        p.get('MAX_THREADS', 'N/A'),
        type_str, 
        p.get('BeamSearchWidth', 'N/A'),
        outputTime,
        outputMemory,
        outputRSSmemory,
        acc_rate,
        outputFirstTime,
        outputPath_str]
    
    writer.writerow(row)
    csv_file.flush()

def process_and_run(p):
    """提取的执行核心流程"""
    check_and_generate_data(p)
    # 如果是真实数据，对 N 个分块文件进行循环跑批
    for n_idx in range(1, p.get('N', 10) + 1):
        p_curr = copy.deepcopy(p)
        p_curr['n_idx'] = n_idx
            
        base_answer = run_c('vanilla Viterbi', p_curr, None, None, None, True)
        if base_answer is None or len(base_answer) != p_curr['obserRouteLEN']:
            print("base ERROR")
            return
        for a in base_answer:
            if a < 0:
                print("base ERROR ele <= 0")
                return
            
        for filename in file_names:
            csv_filename = f"{filename}_result"
            file_exists = os.path.exists(result_path + csv_filename + '.csv')
            with open(result_path + csv_filename + '.csv', 'a', encoding='utf-8', newline='') as csv_file:
                writer = csv.writer(csv_file)
                if not file_exists:
                    writer.writerow(['timestamp', 'K_STATE', 'obserRouteLEN', 'probA','probB', 'MAX_THREADS', 'type', 'BeamSearchWidth', 'time', 'memory', 'RSSmemory', 'accuracy', 'firsttime', 'output'])
                run_c(filename, p_curr, writer, csv_file, base_answer)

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
            p = copy.deepcopy(parameter)
            p['K_STATE'] = k
            p['obserRouteLEN'] = 512
            p['BeamSearchWidth'] = k
            p['MAX_THREADS'] = t
            if p['obserRouteLEN'] < p['MAX_THREADS']*2:
                continue
            parameters.append(p)

    # T Verify
    PeTT = [32,64,128,256,512,1024,2048,4096]
    for tt in PeTT:
        for t in PeT:
            p = copy.deepcopy(parameter)
            p['K_STATE'] = 512
            p['obserRouteLEN'] = tt
            p['BeamSearchWidth'] = 512
            p['MAX_THREADS'] = t
            if p['obserRouteLEN'] < p['MAX_THREADS']*2:
                continue
            parameters.append(p)

    for p in parameters:
        process_and_run(p)

if __name__ == "__main__":
    main()