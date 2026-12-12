__author__ = "David Huggins-Daines <dhuggins@cs.cmu.edu>"
__version__ = "$Revision $"

from struct import unpack, pack
import os
import numpy

LPC = 1
LPCREFC = 2
LPCEPSTRA = 3
LPCDELCEP = 4
IREFC = 5
MFCC = 6
FBANK = 7
MELSPEC = 8
USER = 9
DISCRETE = 10
PLP = 11

_E = 0o000100                
_N = 0o000200          
_D = 0o000400                    
_A = 0o001000                           
_C = 0o002000                      
_Z = 0o004000                          
_K = 0o010000                      
_O = 0o020000                 
_V = 0o040000                               
_T = 0o100000                                 

def open_htk(f, mode='rb', veclen=13):

    if mode in ('r', 'rb'):
        return HTKFeat_read(f)
    elif mode in ('w', 'wb'):
        return HTKFeat_write(f, veclen)
    else:
        raise ValueError("mode 必须是 'r', 'rb', 'w', 或 'wb'")

class HTKFeat_read(object):

    def __init__(self, filename=None):

        self.swap = (unpack('=i', pack('>i', 42))[0] != 42)
        self.fh = None
        if filename is not None:
            self.open(filename)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.fh:
            self.fh.close()

    def __iter__(self):
                            
        if not self.fh:
            raise IOError("文件未打开")
        self.seek(0)
        return self

    def open(self, filename):
        self.filename = filename
                                
        self.fh = open(filename, "rb")
        try:
            self.readheader()
        except BaseException:
            self.fh.close()
            raise

    def readheader(self):

        self.fh.seek(0, 0)          
                     
        header_data = self.fh.read(12)
        if len(header_data) < 12:
            raise IOError("HTK 文件头不完整")

        self.nSamples, self.sampPeriod, self.sampSize, self.parmKind =\
                       unpack(">IIHH", header_data)

        if self.parmKind & _C:
            self.dtype = '>i2'
            self.veclen = self.sampSize // 2         
            if self.parmKind & 0x3f == IREFC:
                                 
                self.A = 32767.0
                self.B = 0.0
            else:
                                      
                self.A = numpy.fromfile(self.fh, dtype='>f4', count=self.veclen)
                self.B = numpy.fromfile(self.fh, dtype='>f4', count=self.veclen)
                if len(self.A)!=self.veclen or len(self.B)!=self.veclen or not numpy.isfinite(self.A).all() or not numpy.isfinite(self.B).all() or numpy.any(self.A==0):
                    raise IOError('invalid HTK compression scales')
        else:
                   
            self.dtype = '>f4'
            self.veclen = self.sampSize // 4         

        self.hdrlen = self.fh.tell()
        itemsize=2 if self.parmKind & _C else 4
        if self.veclen<=0 or self.sampSize%itemsize:
            raise IOError('invalid HTK sample size')
        self.n_frames=self.nSamples-(4 if self.parmKind & _C and (self.parmKind & 0x3f)!=IREFC else 0)
        expected=self.hdrlen+self.n_frames*self.sampSize+(2 if self.parmKind & _K else 0)
        if self.n_frames<=0 or os.fstat(self.fh.fileno()).st_size!=expected:
            raise IOError('HTK payload size does not match header frame count')

    def seek(self, idx):

        self.fh.seek(self.hdrlen + idx * self.sampSize, 0)

    def __next__(self):

        if self.fh.tell()>=self.hdrlen+self.n_frames*self.sampSize:
            raise StopIteration
                       
        vec = numpy.fromfile(self.fh, self.dtype, self.veclen)
        if len(vec) < self.veclen:
            raise IOError('truncated HTK feature vector')

        if self.parmKind & _C:
                                           
            vec = (vec.astype('f') + self.B) / self.A
        return vec

    def readvec(self):

        try:
            return self.__next__()
        except StopIteration:
            return None

    def getall(self):

        self.seek(0)            
                    
        data = numpy.fromfile(self.fh, self.dtype, self.n_frames*self.veclen)
        if data.size!=self.n_frames*self.veclen:
            raise IOError('truncated HTK features')
        trailing=self.fh.read()
        if len(trailing)!=(2 if self.parmKind & _K else 0):
            raise IOError('HTK payload changed during reading')
        data = data.reshape(self.n_frames, self.veclen)

        if self.parmKind & _C:
            data = (data.astype('f') + self.B) / self.A
        return data

class HTKFeat_write(object):

    def __init__(self, filename=None,
                 veclen=13, sampPeriod=100000,
                 paramKind=(MFCC | _O)):
        self.veclen = veclen
        self.sampPeriod = sampPeriod
        self.sampSize = veclen * 4                   
        self.paramKind = paramKind
        self.dtype = '>f4'             
        self.nSamples = 0              
        self.fh = None
        if filename is not None:
            self.open(filename)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def open(self, filename):
        self.filename = filename
                               
        self.fh = open(filename, "wb")
                                                
        self.writeheader()

    def close(self):
                                     
        if self.fh and not self.fh.closed:
            self.writeheader()
            self.fh.close()
            self.fh = None

    def writeheader(self):

        self.fh.seek(0, 0)          
                                       
        self.fh.write(pack(">IIHH", self.nSamples,
                           self.sampPeriod,
                           self.sampSize,
                           self.paramKind))

    def writevec(self, vec):

        if len(vec) != self.veclen:
            raise ValueError(f"向量长度必须是 {self.veclen}, 但得到的是 {len(vec)}")

        numpy.array(vec, dtype=self.dtype).tofile(self.fh)

        self.nSamples += 1

    def writeall(self, arr):

        arr = numpy.atleast_2d(arr)
                               
        for row in arr:
            self.writevec(row)
