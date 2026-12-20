"""Identical-flavor exchange RR. No direct-flavor square or singlet included.
Normalization: Q^2=1 in the EERAD3 sig5ZQ integrand.
"""
import json,re,hashlib,tarfile,ast
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import numpy as np
from abrr_tree import ROOT,tree,inv,event
ARCH='1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb'
SHA=dict(treeZQ='6565207bb1591bf0067d130a8102a2d116e0dbe749ff99fa5b4394c123015b0c',
         sigZQ='d9a7c88a564f86b4ad1f819f9595980afa46aae776c0c067c8f71d532a7c00f0')
NAMES=['AAAA','AB12354','AB15234','AB14352','AB15432']
REF=ROOT/'refs/reference/eerad.tar.gz'
C=(1,0,3,2,4)
X=(0,3,2,1,4)
V=(2,3,0,1,4)
@lru_cache(None)
def extract():
    out={}
    assert hashlib.sha256(REF.read_bytes()).hexdigest()==ARCH
    with tarfile.open(REF) as f:
        for name,digest in SHA.items():
            path,=[k for k in f.getnames() if k.endswith('/src/Zqq/'+name+'.f')]
            raw=f.extractfile(path).read()
            assert hashlib.sha256(raw).hexdigest()==digest
            out[name]=raw.decode()
    return out
@lru_cache(None)
def source():
    data=extract()['treeZQ']
    out={}
    for name in NAMES:
        m=re.search('^      function '+name+r'\(.*?^      end\s*$',data,re.S|re.M)
        rows=m.group().splitlines()
        statements=[]
        for line in rows:
            if len(line)<7:continue
            if line[5]==' ':
                if '=' in line:statements.append(line[6:].strip())
            else:statements[-1]+=line[6:].strip()
        # Integer arithmetic after combining Fortran continuation lines.
        txt='\n'.join(statements).replace('0d0','0')
        syntax=ast.parse(txt)
        for node in ast.walk(syntax):
            if isinstance(node,ast.Constant):assert isinstance(node.value,int)
            assert isinstance(node,(ast.Module,ast.Assign,ast.Name,ast.Load,ast.Store,ast.BinOp,ast.UnaryOp,ast.USub,ast.UAdd,ast.Add,ast.Sub,ast.Mult,ast.Pow,ast.Constant)),type(node)
        out[name]=dict(text=txt,start=data[:m.start()].count('\n')+1,n=len(statements),code=compile(syntax,'treeZQ.f','exec'))
    return out
def evaluate(s):
    assert len(s)==10
    out=[]
    for nm,Q in source().items():
        env={f'y{i}{j}':v for (i,j),v in zip(combinations(range(1,6),2),s)}
        exec(Q['code'],{'__builtins__':{}},env)
        out.append(env[nm])
    return out

def currents(p,order=tuple(range(5)),**kw):
    v=tree(p[list(order)],**kw)
    v=v.transpose(2,0,1,*[3+int(ix) for ix in np.argsort(order[:4])]).reshape(3,-1)
    P,S,W=v
    return np.array([P,S,.5*(P+S)+W,.5*(P+S)-W])
def overlaps(p):
    d=currents(p);x=currents(p,X)
    gram=(d@x.conj().T).real/8
    return np.r_[gram[:2,:2].sum(),gram[1,3],gram[0,2],gram[3,1],gram[2,0]]
ORIENT=(tuple(range(5)),C,V,(3,2,1,0,4))
def project(a):
    # dPi5=(16 pi^2)^3 dPhi5/Phi2, and a^3. FFF,FFA,FAA.
    K=a[0];J=sum(a[1:])
    return np.array([-K/2,(3*K-J)/4,(J-2*K)/8])
def rr(p):
    avg=sum(np.array(evaluate(inv(p[list(o)]))) for o in ORIENT)/4
    return project(avg)
def sig(p):
    a=evaluate(inv(p))
    K=a[0];J=sum(a[1:]);Ks=(K+evaluate(inv(p[list(C)]))[0])/2
    return np.array([-K/2,(Ks-J+2*K)/4,(J-Ks-K)/8])
if __name__=='__main__':
    rng=np.random.default_rng(2102)
    print({k:d["n"] for k,d in source().items()})
    for i in range(3):
        p=event(rng)
        print('src',evaluate(inv(p)))
        print('probe',overlaps(p))
