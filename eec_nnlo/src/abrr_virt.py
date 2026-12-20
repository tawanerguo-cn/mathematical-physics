"""Primary finite four-quark RV after subtracting both complete quark form factors.
BDKW sl primitive (MCFM 10.3.1 Wbb/fsl.f) and EERAD3 independent arithmetic.
"""
from pathlib import Path
import ast,hashlib,re
from functools import lru_cache
import numpy as np
from singlet_rv import angles,L0,L1,box,tri
from abrr_tree import ROOT,inv,dot

@lru_cache(None)
def source():
    raw=(ROOT/'refs/mcfm/Wbb/fsl.f').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='cf40125c76620b1731a740b624294136d9e9e0ee204f290d121e1aa2741eb2c5'
    lines=[]
    for row in raw.decode().splitlines():
        if len(row)<7 or row[0]!=' ':continue
        st=row[6:].strip().lower()
        if row[5]==' ':lines.append(st)
        else:lines[-1]+=st
    out=[]
    for line in lines:
        if not re.match(r'^(s[0-9]+|t0)\s*=',line):continue
        var,expr=line.replace(' ','').replace('cone','1').replace('._dp','.').split('=')
        expr=re.sub('j([1-6])',r'\1',expr)
        expr=re.sub(r'(s|za|zb)\(([1-6]),([1-6])\)',r'\1[\2,\3]',expr)
        tree=ast.parse(expr,mode='eval')
        for node in ast.walk(tree):
            assert isinstance(node,(ast.Expression,ast.Name,ast.Load,ast.Call,ast.UnaryOp,ast.USub,ast.UAdd,ast.BinOp,ast.Div,ast.Pow,ast.Add,ast.Sub,ast.Mult,ast.Subscript,ast.Tuple,ast.Constant)),type(node)
        out.append((var,compile(tree,'MCFM/fsl','eval')))
    assert out[-1][0]=='t0'
    return out

def sl(q):
    za,zb,s=q
    t=lambda i,j,k:s[i,j]+s[j,k]+s[i,k]
    T=(-za[4,5]*zb[1,3]*(-za[1,2]*zb[1,6]+za[2,3]*zb[3,6])/t(1,2,3)
       +za[2,4]*(za[2,5]*zb[1,2]+za[4,5]*zb[1,4])*zb[3,6]/t(1,2,4))/(s[1,2]*s[5,6])
    tr=tri(s[1,2],s[3,4],s[5,6])
    def full(a,b,c,d):
        return box(a,b,c,d)+((a-c-d)/2+c*d/b)*tr
    env=dict(za=za,zb=zb,s=s,t=t,l0=L0,l1=L1,lnrat=lambda x,y:np.log(x/y),i3m=lambda *_:tr,lsm1_2mh=full)
    for v,f in source():env[v]=eval(f,{'__builtins__':{}},env)
    return T,env['t0']

def bdk(p,axes=np.eye(3)):
    p=np.asarray(p).reshape(-1,4,4)
    q=angles(p,axes)
    b=v=0
    for i,j in [(3,2),(2,3)]:
        inds=[0,i,j,0,1,4,5]
        T,F=sl(tuple(a[np.ix_(inds,inds)] for a in q))
        b+=np.abs(T)**2
        v+=(T.conj()*F).real
    def avg(x):return 8*x.reshape(-1,6).sum(axis=-1)
    return avg(b),avg(2*v-b)

def remainder(p):
    return bdk(p)[1]

@lru_cache(None)
def eref():
    import ctypes,subprocess,tempfile,os,shlex,shutil
    from amplitude_antenna import read_member
    raw=read_member('src/Zqq/virtZQ.f')
    assert hashlib.sha256(raw).hexdigest()=='8588bb0bab37633e4ef760766fe07591358db8b9c8bc818fff9884693efa0432'
    source=raw.decode()
    bodies=source[source.index('      subroutine setup('):source.index('c     Wrappers for loop functions')]
    bodies+=source[source.index('      function ua12('):source.index('      function uc12(')]
    fc=shlex.split(os.environ.get('FC','gfortran'))
    if fc==['gfortran'] and not shutil.which(fc[0]):
        local=ROOT/'refs/reference/compiler.txt'
        if local.is_file():fc=shlex.split(local.read_text())
    with tempfile.TemporaryDirectory() as D:
        path=Path(D)/'virt.f'
        path.write_text(bodies)
        lib=Path(D)/'virt.so'
        subprocess.run([*fc,'-shared','-fPIC','-O1','-fdefault-real-8','-fdefault-double-8',str(path),'-o',str(lib)],check=True)
        mod=ctypes.CDLL(str(lib))
    setup=mod.setup_
    setup.argtypes=[ctypes.POINTER(ctypes.c_double)]*6
    setup.restype=None
    for t in (mod.ua12_,mod.ub12_):
        t.argtypes=[ctypes.POINTER(ctypes.c_int)]*4
        t.restype=ctypes.c_double
    def run(p):
        setup(*map(ctypes.c_double,inv(p)))
        return np.array([[f(*map(ctypes.c_int,ii)) for f in (mod.ua12_,mod.ub12_)] for ii in [(1,2,4,8),(2,1,4,8),(1,2,8,4),(2,1,8,4)]])
    return run
