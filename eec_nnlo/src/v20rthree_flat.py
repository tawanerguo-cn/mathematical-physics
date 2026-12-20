"""Pack the integer numerators supplied by the native transport without
rebuilding FLINT rationals until the next axis. Every b row shares a positive
denominator. Only integer addition and multiplication are used inside a fibre.
"""
from functools import lru_cache
from math import gcd,lcm
import marshal,zlib,tempfile


class Spool:
    """Move large compressed payloads out of the active dictionary."""
    def __init__(self,path):
        self.file=tempfile.TemporaryFile(dir=path,prefix="v20rthree_rows_",mode="w+b")
        self.size=0

    def append(self,data):
        pos=self.size
        self.file.seek(pos)
        self.file.write(data)
        self.size+=len(data)
        return Chunk(self,pos,len(data))

    def read(self,pos,n):
        self.file.seek(pos)
        raw=self.file.read(n)
        assert len(raw)==n
        return raw

    def close(self):
        self.file.close()


class Chunk:
    __slots__=("spool","pos","n")
    def __init__(self,spool,pos,n):
        self.spool,self.pos,self.n=spool,pos,n

    def read(self):
        return self.spool.read(self.pos,self.n)


@lru_cache(2048)
def repeat(D,n):
    return tuple(d for d in D for _ in range(n))


@lru_cache(4096)
def align(A,B,n):
    D=tuple(lcm(a,b)for a,b in zip(A,B,strict=True))
    return D,repeat(tuple(d//a for a,d in zip(A,D)),n),repeat(tuple(d//b for b,d in zip(B,D)),n)


class Vector:
    __slots__=("v","D","nc")
    def __init__(self,v,D,nc):
        self.v=v
        self.D=D
        self.nc=nc
        assert len(v)==len(D)*nc

    def __bool__(self):
        return any(self.v)

    def __neg__(self):
        return Vector(tuple(-x for x in self.v),self.D,self.nc)

    def __mul__(self,a):
        assert isinstance(a,int)
        return Vector(tuple(a*x for x in self.v),self.D,self.nc)

    def __add__(self,B):
        assert self.nc==B.nc
        if self.D==B.D:
            return Vector(tuple(a+b for a,b in zip(self.v,B.v,strict=True)),self.D,self.nc)
        D,u,v=align(self.D,B.D,self.nc)
        return Vector(tuple(a*x+b*y for a,b,x,y in zip(self.v,B.v,u,v,strict=True)),D,self.nc)


class Cell:
    __slots__=("raw","D","nc","skip")
    def __init__(self,A):
        self.D=A.D
        self.nc=A.nc
        self.skip=next((i//self.nc for i,v in enumerate(A.v)if v),len(A.D))
        # Only local tuples of integers are serialized. The bytes are never
        # read from an external file, nor do they enter a result checkpoint.
        self.raw=zlib.compress(marshal.dumps(A.v,2),1)if self.skip<len(A.D)else b""

    @property
    def nr(self):
        return len(self.D)

    def __bool__(self):
        return bool(self.raw)

    def spill(self,spool):
        if isinstance(self.raw,bytes) and len(self.raw)>150:
            self.raw=spool.append(self.raw)

    def matrix(self):
        raw=self.raw.read()if isinstance(self.raw,Chunk)else self.raw
        values=marshal.loads(zlib.decompress(raw))if raw else (0,)*(self.nr*self.nc)
        return Vector(values,self.D,self.nc)

    def __add__(self,B):
        if not B:
            return self
        if not self:
            return B
        return Cell(self.matrix()+B.matrix())

    @property
    def data(self):
        def fraction(a,d):
            if not a:
                return "0"
            g=gcd(a,d)
            return str(a//g) if g==d else str(a//g)+"/"+str(d//g)
        row=self.matrix()
        values=" ".join(fraction(a,d)for a,d in zip(row.v,repeat(self.D,self.nc),strict=True))
        return zlib.compress(values.encode("ascii"),1)


def parse(values,D,nc):
    return Cell(Vector(tuple(map(int,values)),D,nc))
