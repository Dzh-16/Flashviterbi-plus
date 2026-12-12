import hashlib
import os
import tempfile
from pathlib import Path

import numpy as np

def validate_b_file(path, states, frames):
    path=Path(path)
    before=path.stat()
    sha=hashlib.sha256()
    count=0
    def lines(stream):
        nonlocal count
        for line in stream:
            count+=1
            sha.update(line)
            if not line.strip():
                raise ValueError(f'blank B row {count}: {path}')
            yield line
    if frames<=0 or states<=0 or before.st_size==0:
        raise ValueError(f'empty B or invalid dimensions: {path}')
    try:
        with path.open('rb') as stream:
            values=np.loadtxt(lines(stream),dtype=np.float64,ndmin=2,comments=None)
    except ValueError as error:
        raise ValueError(f'invalid B {path}: {error}') from error
    if count!=frames or values.shape!=(frames,states):
        raise ValueError(f'B shape {values.shape}, physical rows {count}, expected {(frames,states)}: {path}')
    if not np.isfinite(values).all() or (values<0).any():
        raise ValueError(f'nonfinite/negative B: {path}')
    after=path.stat()
    if (before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns):
        raise ValueError(f'B changed during validation: {path}')
    return dict(rows=frames,columns=states,zero_fraction=float(np.count_nonzero(values==0)/values.size),
                sha256=sha.hexdigest())

def save_array_atomic(path,array,**kwargs):
    path=Path(path)
    fd,tmp=tempfile.mkstemp(prefix='.'+path.name+'.',suffix='.partial',dir=path.parent)
    try:
        with os.fdopen(fd,'w') as stream:
            np.savetxt(stream,array,**kwargs)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
