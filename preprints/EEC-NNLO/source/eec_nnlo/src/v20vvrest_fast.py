# SPDX-License-Identifier: GPL-3.0-or-later
"""Sparse C++ implementation of the exact v20virt_blocks coefficient table.

Build inside build/v20vvrest only. Scalar functions are taken from the same
pinned setup switch as the reference hard kernel. No fit to any phase point.
"""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import gzip,json,os,ctypes,shutil,subprocess
import numpy as np
from v20virt_blocks import letters,orbit
from v20virt_build import source,root
folder=root/'build/v20vvrest'
path=root/'results/v20virt_blocks.json.gz'
cpp=root/'src/v20vvrest_fast.cpp'

def scalar(name):
    f,*a=name
    if f=='one':return '1d0'
    if f=='z2':return 'acos(-1d0)**2/6d0'
    if f=='log':
        i,j=[letters.index(k)+1 for k in a]
        return f'log(mass({j})/mass({i}))'
    def mask(v):return str(sum(1<<(int(i)-1)for i in v))
    return f+'('+','.join(map(mask,a))+')'

def setup(labels,quad):
    s=source(quad);s=s[:s.index('      subroutine vrloop')]
    common=s[s.index('      common/Ls/'):s.index('      common/Lsa/')]
    s+="""
      subroutine vrestform(arg,mass,out)
      implicit real*8(a-o,q-z)
      implicit integer(p)
      dimension arg(6),mass(11),out(410)
"""+common+"""
      call vrsetup(arg)
"""
    for i,q in enumerate(labels,1):
        t=f'      out({i})='+scalar(q)
        assert len(t)<=72
        s+=t+'\n'
    return s+'      end\n'
def digest(*arrs):
    h=sha256()
    for a in arrs:h.update(a.tobytes(order='C'))
    return h.hexdigest()

def generate():
    tab=json.loads(gzip.decompress(path.read_bytes()))
    assert tuple(tab['letters'])==letters and tab['divisor']==2304
    # One multiplication DAG for the complete set of Laurent monomials.
    initial=[(0,)*10]
    for j in range(10):
        for q in (1,-1):initial.append((0,)*j+(q,)+(0,)*(9-j))
    index={e:i for i,e in enumerate(initial)}
    mul=[]
    def record(e):
        if e in index:return index[e]
        # Keep the pair powers separate from the four three-leg masses.
        for i in (6,3,8,1,4,2,5,7,9):
            if any(e[:i])and any(e[i:]):
                lt=e[:i]+(0,)*(10-i)
                rt=(0,)*i+e[i:]
                break
        else:
            i=next(i for i,j in enumerate(e)if j)
            v=1 if e[i]>0 else -1
            lt=(0,)*i+(v,)+(0,)*(9-i)
            rt=e[:i]+(e[i]-v,)+e[i+1:]
        x,y=record(lt),record(rt)
        mul.append((x,y))
        m=len(index);index[e]=m
        return m
    labels=[];coefs=[];cells=[];terms=[]
    for key,r in tab['tab']:
        key=tuple(key)
        base=[defaultdict(list)for _ in range(6)]
        for j,(e,q) in enumerate(r):
            assert not e[-1]
            a,b,c,d,f,g=q
            # Precondition the three colour channels by the most frequent
            # rational directions. Inverted exactly in C++ with divisor 9216.
            w=(a,2*(b+a),4*c+2*b+a,2*d,4*f+2*d,4*g)
            for row,v in zip(base,w):
                if v:row[v].append(j)
        for label,sequences in orbit(key).items():
            p=sequences[0][:10]
            ids=[record(tuple(e[i]for i in p))for e,q in r]
            for j,row in enumerate(base):
                if row:
                    for coef,idx in sorted(row.items(),key=lambda t:abs(t[0])):
                        terms.extend(ids[i]for i in idx)
                        coefs.append((coef,len(terms)))
                    cells.append((len(labels),j,len(coefs)))
            labels.append(label)
    assert len(labels)==410 and len(index)<65536,len(index)
    A=np.array(mul,dtype=np.uint16)
    B=np.array(coefs,dtype=np.int32)
    C=np.array(cells,dtype=np.int32)
    D=np.array(terms,dtype=np.uint16)
    return (A,B,C,D),labels

@lru_cache(None)
def table():
    folder.mkdir(parents=True,exist_ok=True)
    sig=sha256(path.read_bytes()+Path(__file__).read_bytes()).hexdigest()[:16]
    cache=folder/('blocks_'+sig+'.npz')
    if not cache.exists():
        a,labels=generate()
        np.savez_compressed(cache,*a,labels=json.dumps(labels))
    with np.load(cache,allow_pickle=False)as f:
        a=[f['arr_'+str(i)]for i in range(4)]
        labels=json.loads(str(f['labels']))
    assert len(labels)==410 and len(a[0])+21<65536
    return a,labels

def build(quad=False,mixed=False):
    arr,labels=table()
    if quad and mixed:raise ValueError
    s=setup(labels,quad or mixed)
    sha=sha256(s.encode()+cpp.read_bytes()).hexdigest()[:12]
    tag='q'if quad else 'm'if mixed else 'e'
    stem=tag+'_'+sha
    dst=folder/(stem+'.dll')
    if not dst.exists():
        (folder/(stem+'.f')).write_text(s,encoding='utf8')
        p='16'if quad or mixed else '10'
        subprocess.run(['gfortran','-ffixed-line-length-72','-O2','-march=x86-64','-fno-math-errno','-w',
                '-freal-4-real-'+p,'-freal-8-real-'+p,'-c',stem+'.f'],cwd=folder,check=True)
        flags=['-DQUAD']if quad else ['-DMIX']if mixed else []
        subprocess.run(['g++','-std=gnu++17','-march=x86-64','-O3','-fno-math-errno',*flags,
                str(cpp),stem+'.o','-lgfortran','-lquadmath','-shared','-o',dst.name],cwd=folder,check=True)
    return dst,arr

@lru_cache(None)
def kernel(quad=False,mixed=False):
    """Single-threaded (...,6) -> (...,6), same six-colour order as v20virt_full."""
    dll,arr=build(quad,mixed)
    with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
        lib=ctypes.CDLL(str(dll))
    v=lib.vrestinit;v.argtypes=[ctypes.c_int,ctypes.c_void_p]*4;v.restype=None
    v(*(x for a in arr for x in (len(a),a.ctypes.data)))
    f=lib.vrestcall
    f.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];f.restype=None
    def call(s):
        s=np.ascontiguousarray(s,dtype='d')
        if s.shape[-1]!=6:raise ValueError('need s12,s13,s14,s23,s24,s34')
        out=np.empty_like(s)
        f(s.size//6,s.ctypes.data,out.ctypes.data)
        return out
    return call
if __name__=='__main__':
    from time import perf_counter
    from v20vvrest_mom import load_kernel
    t=perf_counter()
    x=np.array([[.14,.19,.18,.21,.12,.16],[.1,.2,.15,.25,.12,.18]])
    f=kernel()
    print('build',perf_counter()-t,[len(k)for k in table()[0]],flush=True)
    y=f(x)
    print('test',y,load_kernel('full')(x),flush=True)
    vec=np.tile(x,(40,1))
    t=perf_counter()
    y=f(vec)
    print('ms/point',(perf_counter()-t)*1000/len(vec),flush=True)
