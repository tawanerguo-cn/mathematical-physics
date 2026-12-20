"""Read He, Xing, Yang, Zhu arXiv 2503.20441v2 public HPL expressions without evaluation."""
from pathlib import Path
from fractions import Fraction as Q
import ast,hashlib,json,tarfile,re
from collections import defaultdict
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
from moments_gpl import shuffle
N=13  # order, CF, CA, F, S, x, x-1, x+1, zeta2 to zeta6
U=(0,)*N
ONE={(U,()):Q(1)}
def letter(i,c=1):
    p=list(U);p[i]=1
    return {(tuple(p),()):Q(c)}
def hpl(w,c=1):
    return {(U,w):Q(c)}
def add(a,b,sign=1):
    out=dict(a)
    for k,c in b.items():out[k]=out.get(k,0)+sign*c
    return {k:c for k,c in out.items() if c}

def mul(a,b):
    if not a or not b:return {}
    out=defaultdict(int)
    for (i,wi),c in a.items():
        for (j,wj),d in b.items():
            p=tuple(u+v for u,v in zip(i,j))
            for w,g in shuffle(wi,wj).items():out[p,w]+=c*d*g
    return dict(out)
def invert(a):
    assert len(a)==1
    (p,w),c=next(iter(a.items()))
    assert not w and c
    return {(tuple(-i for i in p),()):1/c}
variables={'cf':letter(1),'ca':letter(2),'nf':letter(3,2),'order':letter(0),
    'sing':letter(4,Q(1,16)),'x':letter(5),'fl11':ONE,'flg11':ONE,'flagxto1':ONE,
    'LX':hpl((1,)),'D':hpl((8,))}
for i in range(2,7):variables['Z'+str(i)]=letter(6+i)
for i in range(6):variables['P'+str(i)]=hpl((9+i,))
def read(node,den=False):
    if isinstance(node,ast.Constant) and type(node.value)==int:return {(U,()):Q(node.value)} if node.value else {}
    if isinstance(node,ast.Name):return variables[node.id]
    if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):return add({},read(node.operand),-1)
    if not isinstance(node,ast.BinOp):raise TypeError(ast.dump(node))
    op=node.op
    if type(op)==ast.Pow:
        n=node.right.value
        assert isinstance(n,int) and 0<=n<=30,n
        z=read(node.left,den)
        t=ONE
        for _ in range(n):t=mul(t,z)
        return t
    if type(op)==ast.Div:
        z=read(node.left)
        return mul(z,invert(read(node.right,True))) if z else {}
    a=read(node.left,den)
    if type(op)==ast.Mult:
        if not a:return {}
        return mul(a,read(node.right,den))
    assert isinstance(op,(ast.Add,ast.Sub))
    t=add(a,read(node.right,den),1 if type(op)==ast.Add else -1)
    if den and len(t)==2:
        if t==add(variables['x'],ONE,-1):return letter(6)
        if t==add(variables['x'],ONE):return letter(7)
    return t

def parse(t):
    t=re.sub(r'\s','',t)
    t=t.replace('as','order').replace('^','**').replace('Log[muF2/Q2]','0').replace('Log[muR2/muF2]','0')
    t=t.replace('Log[1-x]','LX').replace('hold[d33c/nc]','sing').replace('delta[1-x]','D')
    t=re.sub(r'zeta\[([2-6])\]',r'Z\1',t)
    t=re.sub(r'plusD\[([0-5]),1-x\]',r'P\1',t)
    def repl(m):
        w=tuple(map(int,m.group(1).split(',')))
        key='word'+''.join('M' if x==-1 else str(x) for x in w)
        variables[key]=hpl(w,(-1)**w.count(1))
        return key
    t=re.sub(r'H\[\{([0-9,\-]+)\},x\]',repl,t)
    return read(ast.parse(t,mode='eval').body)

def run():
    path=ROOT/'refs/moments_2503.20441.src'
    if not path.exists():
        from urllib.request import urlopen
        p=urlopen('https://arxiv.org/src/2503.20441v2',timeout=120).read()
    else:p=path.read_bytes()
    sha=hashlib.sha256(p).hexdigest()
    import io
    out={}
    with tarfile.open(fileobj=io.BytesIO(p),mode='r:gz') as f:
        digest={}
        for pol in 'TL':
            fname='anc/SIA_'+pol+'N3LO.m'
            raw=f.extractfile(fname).read()
            digest[fname]=hashlib.sha256(raw).hexdigest()
            expected=dict(T='6edd57dd54db10a2d41716e70dce44e775b5e2ab017b8f990f258a287b533639',L='78d028741e0f614f9d2835a9ec48257405d2f93f55ca0340843f7c88680c12d5')
            if digest[fname]!=expected[pol]:raise ValueError('Unrecognized SIA ancillary version')
            t=re.sub(r'\s','',raw.decode())
            arr=re.split(r'c.\[.*?\]=',t)[1:]
            assert len(arr)==3 and 'gq' in t[:25] and t.index('qpq')<t.index('qqV')
            for channel,expr in zip(['g','p','v'],arr):
                part=parse(expr.rstrip(';'))
                print('parsed',pol,channel,len(part),flush=True)
                out[pol+channel]=[[list(q),list(w),str(c)] for (q,w),c in part.items() if c]
    print(digest)
    (ROOT/'data/moments_sia.json').write_text(json.dumps(dict(archive_sha256=sha,sha256=digest,terms=out),separators=(',',':')))
if __name__=='__main__':run()
