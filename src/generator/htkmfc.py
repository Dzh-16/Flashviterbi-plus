# Copyright (c) 2007 Carnegie Mellon University

"""读写 HTK 特征文件。

这个模块用于读取和写入 HTK 使用的声学特征文件。
"""

__author__ = "David Huggins-Daines <dhuggins@cs.cmu.edu>"
__version__ = "$Revision $"

from struct import unpack, pack
import numpy

# 定义 HTK 特征类型的常量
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

# 定义参数类型的位掩码 (bitmask) 常量，通过位运算组合使用
_E = 0o000100 # 包含能量 (energy)
_N = 0o000200 # 抑制了绝对能量
_D = 0o000400 # 包含一阶差分 (delta) 系数
_A = 0o001000 # 包含二阶差分 (acceleration) 系数
_C = 0o002000 # 数据被压缩过 (compressed)
_Z = 0o004000 # 静态系数经过零均值处理 (zero mean)
_K = 0o010000 # 包含CRC校验和 (checksum)
_O = 0o020000 # 包含第0个倒谱系数 (c0)
_V = 0o040000 # 包含VQ数据 (Vector Quantization)
_T = 0o100000 # 包含三阶差分 (third differential) 系数

def open_htk(f, mode='rb', veclen=13):
    """打开一个 HTK 格式的特征文件用于读取或写入。
    
    参数:
        f: 文件名 (str) 或文件对象。
        mode (str): 'rb' (读取) 或 'wb' (写入)。
        veclen (int): 写入文件时使用的向量维度 (仅在写入模式下有效)。
    """
    if mode in ('r', 'rb'):
        return HTKFeat_read(f)
    elif mode in ('w', 'wb'):
        return HTKFeat_write(f, veclen)
    else:
        raise ValueError("mode 必须是 'r', 'rb', 'w', 或 'wb'")

class HTKFeat_read(object):
    "读取 HTK 格式特征文件的类"
    def __init__(self, filename=None):
        # 检测系统的字节序（大端/小端）
        # 将整数42按大端字节序打包，再用系统本地字节序解包
        # 如果结果不等于42，说明系统是小端字节序，需要进行字节交换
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
        # 实现迭代器协议，使得可以逐帧遍历特征
        if not self.fh:
            raise IOError("文件未打开")
        self.fh.seek(12, 0) # 跳过12字节的文件头
        return self

    def open(self, filename):
        self.filename = filename
        # 使用 'rb' (二进制读取) 模式打开文件
        self.fh = open(filename, "rb")
        self.readheader()

    def readheader(self):
        """读取并解析文件头信息"""
        self.fh.seek(0, 0) # 移动到文件开头
        # 读取12字节的头部信息
        header_data = self.fh.read(12)
        if len(header_data) < 12:
            raise IOError("HTK 文件头不完整")

        # 按大端字节序 ('>') 解析头部信息: 
        # nSamples (4字节无符号整数), sampPeriod (4字节无符号整数),
        # sampSize (2字节无符号短整数), parmKind (2字节无符号短整数)
        self.nSamples, self.sampPeriod, self.sampSize, self.parmKind = \
                       unpack(">IIHH", header_data)
        
        # 检查特征是否被压缩
        if self.parmKind & _C:
            self.dtype = 'h' # 压缩数据的类型是短整型 (2字节)
            self.veclen = self.sampSize // 2 # 计算向量维度
            if self.parmKind & 0x3f == IREFC:
                # IREFC 压缩类型的特殊处理
                self.A = 32767.0
                self.B = 0.0
            else:
                # 读取用于解压的缩放因子 A 和偏移量 B
                self.A = numpy.fromfile(self.fh, dtype='>f4', count=self.veclen)
                self.B = numpy.fromfile(self.fh, dtype='>f4', count=self.veclen)
        else:
            # 未压缩数据
            self.dtype = '>f4' if self.swap else '<f4' # 根据字节序选择数据类型
            self.veclen = self.sampSize // 4 # 计算向量维度
        
        # 记录头部信息的总长度（包括压缩参数），方便后续寻址
        self.hdrlen = self.fh.tell()

    def seek(self, idx):
        """定位到第 idx 个特征向量"""
        self.fh.seek(self.hdrlen + idx * self.sampSize, 0)

    def __next__(self):
        """读取下一个特征向量（用于迭代）"""
        # 从文件中读取一个向量的数据
        vec = numpy.fromfile(self.fh, self.dtype, self.veclen)
        if len(vec) < self.veclen:
            # 如果读到文件末尾，则停止迭代
            raise StopIteration
        
        # 如果数据是压缩的，进行解压操作
        if self.parmKind & _C:
            # 解压公式: (C + B) / A，其中 C 是压缩后的值
            vec = (vec.astype('f') + self.B) / self.A
        return vec

    def readvec(self):
        """读取单个向量的便捷方法"""
        try:
            return self.__next__()
        except StopIteration:
            return None

    def getall(self):
        """一次性读取所有特征向量"""
        self.seek(0) # 定位到数据区的开头
        # 读取文件中的所有数据
        data = numpy.fromfile(self.fh, self.dtype)
        
        if self.parmKind & _K: # 检查是否存在CRC校验和
            # 移除并忽略文件末尾的校验和 (CRC是2字节)
            data = data[:-1] # numpy fromfile reads elements, so assuming CRC is one element (short)
        
        # 将一维数组重塑为 (帧数, 向量维度) 的二维数组
        n_frames = len(data) // self.veclen
        data = data.reshape(n_frames, self.veclen)
        
        if self.swap:
            data = data.byteswap()

        # 如果数据是压缩的，对整个矩阵进行解压
        if self.parmKind & _C:
            data = (data.astype('f') + self.B) / self.A
        return data

class HTKFeat_write(object):
    "写入 HTK 格式特征文件的类"
    def __init__(self, filename=None,
                 veclen=13, sampPeriod=100000,
                 paramKind=(MFCC | _O)):
        self.veclen = veclen
        self.sampPeriod = sampPeriod
        self.sampSize = veclen * 4 # 每帧的字节数 (浮点数占4字节)
        self.paramKind = paramKind
        self.dtype = '>f4' # 始终以大端字节序写入
        self.nSamples = 0 # 初始化样本（帧）计数器
        self.fh = None
        if filename is not None:
            self.open(filename)

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.close()

    def open(self, filename):
        self.filename = filename
        # 以 'wb' (二进制写入) 模式打开文件
        self.fh = open(filename, "wb")
        # 先写入一个占位的头部信息，此时样本数 (self.nSamples) 为 0
        self.writeheader()

    def close(self):
        # 在关闭文件前，用最终的样本总数更新文件头并关闭文件句柄
        if self.fh and not self.fh.closed:
            self.writeheader()
            self.fh.close()
            self.fh = None

    def writeheader(self):
        """将头部信息写入文件"""
        self.fh.seek(0, 0) # 定位到文件开头
        # 将头部信息打包成大端字节序 ('>') 的二进制格式并写入
        self.fh.write(pack(">IIHH", self.nSamples,
                           self.sampPeriod,
                           self.sampSize,
                           self.paramKind))

    def writevec(self, vec):
        """写入单个特征向量"""
        if len(vec) != self.veclen:
            raise ValueError(f"向量长度必须是 {self.veclen}, 但得到的是 {len(vec)}")
        
        # 将向量转换为numpy数组并写入文件
        numpy.array(vec, dtype=self.dtype).tofile(self.fh)
        
        # 更新已写入的样本总数 (帧数)
        self.nSamples += 1

    def writeall(self, arr):
        """一次性写入所有特征向量"""
        # 确保输入是二维数组
        arr = numpy.atleast_2d(arr)
        # 遍历二维数组的每一行（每一帧），并逐一写入
        for row in arr:
            self.writevec(row)