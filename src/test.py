import re, subprocess, os, csv, copy, sys
from datetime import datetime

modified_path = './FLASH/src/program/simu/modified/'


if __name__ == "__main__":
    modified_filename = 'FLASH_Viterbi_multithread_nolock_modified'
    cmd = ['/usr/bin/time', '-v', modified_path + modified_filename]
    run_result = subprocess.run(cmd, capture_output=True, text=True)
    output = run_result.stdout
    print(re.search(r"Max RSS memory:\s*(\d+)\s*KB", output).group(1))