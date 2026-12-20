"""Small-angle RV (k,ell)=(0,1). Stream projective source terms from the
original loop shifts, before any four-body Taylor coefficient is taken."""
import gzip,json,time
from collections import defaultdict
from v20input import save_lines,results,Q
from v20kernel import family
from v20rmv import lanes

def selected():
    for g,i,k,j,E,N,I,sw,w,l in lanes():
        if (k,j)==(0,1):
            assert not sw and N[I[-1]]^N[I[0]]==3
            yield g,i,E,N,I,l-2

def folder(n):
    d=results/f'v20r01_{n}'
    d.mkdir(exist_ok=True)
    return d

def packed(q):
    # Compact representation at low orders; larger powers are unbounded.
    return bytes(q).hex()if max(q)<256 else list(map(int,q))
def exps(q):return tuple(bytes.fromhex(q))if isinstance(q,str)else tuple(q)

def source(g,E,N,I,n):
    f=family('RV',g)
    O=tuple(i for i in range(len(N)) if i not in I)
    assert f.e==E and f.M==N and len(O)<=2
    out=defaultdict(lambda:defaultdict(Q));k=0
    # f.terms() materializes tuple(f.loop_terms()) for future passes.
    # Each source here is consumed once, so stream exactly those terms.
    for c,j,S,V,d,w in f.loop_terms():
        D=(d-sum(V))//2
        A=len(N)-2-D
        uv=tuple(V[i] for i in O)
        t=2-len(I)+D+sum(uv)
        m=S[0]-E.count(3)+t
        if m>n:continue
        k+=1
        p=2*A-len(N)-sum(V)
        L=V[I[0]]+t+1
        R=V[I[-1]]+t+1
        M=V[I[1]] if len(I)==3 else 0
        a=(c,m,t,p,*uv)
        out[a][(*S[1:],L,R,M,j)]+=w
    return k,out

def rows(g,i,E,N,I,l,n):
    k,T=source(g,E,N,I,n)
    yield [g,i,E,N,I,l,n,k]
    for a,F in sorted(T.items()):
        vals=[(packed(p),str(v))for p,v in F.items()if v]
        if vals:yield [a,vals]

def load_source(g,n):
    with gzip.open(folder(n)/f's{g}.gz','rt',encoding='utf8')as fp:
        head=json.loads(next(fp));assert head[0]==g and head[6]==n
        for line in fp:
            a,F=json.loads(line)
            yield a,{exps(p):Q(v)for p,v in F}

def make(n):
    tic=time.perf_counter()
    for g,i,E,N,I,l in selected():
        path=folder(n)/f's{g}.gz'
        if path.is_file():continue
        tmp=path.with_suffix('.part')
        save_lines(tmp,rows(g,i,E,N,I,l,n))
        tmp.replace(path)
        print('source',g,path.stat().st_size,round(time.perf_counter()-tic,2),flush=True)
if __name__=='__main__':
    import sys
    make(int(sys.argv[1])if len(sys.argv)>1 else 0)
