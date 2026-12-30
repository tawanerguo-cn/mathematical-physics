"""Analytic correction for r=x2 ->0 and both transverse momenta large."""
from v20endFApoly import *
from v20endFAvert import Vertical
from v20endFAhor import Horizontal,coefs
from v20endFAword import formwords
from v20endFApoleexact import run as exact
import sympy as sy

def resonant(c,idx):
    I,J,T=groups()[idx]
    k=I.count(15)
    for col,j,x,d,n,q in records(idx,c,1):
        if d[2]<0 or x[2]-sum(d)+1+k!=0:continue
        assert d[2]==0 and d[1]+d[3]==k+1 and d[0]in (-1,0)
        yield col,j,x,d,n,q

def face(c,part=1,indices=(60,62,63)):
    R=defaultdict(zero0)
    for idx in indices:
        I,J,T=groups()[idx]
        k=I.count(15)
        Z=defaultdict(Q)
        for col,j,x,d,n,q in resonant(c,idx):
            Z[j,tuple(x),d[0]]+=Q(n,q)
        A=[(c,j,x,(d,k+1,0,0,-1),int(w.p),int(w.q))for (j,x,d),w in Z.items()if w]
        groups()[819]=I,J,A
        for (i,u),v in raw(819,c,1).items():
            h=list(u)
            n=sum(h[j]for j in (3,4,10,16,17))
            assert n<=-1
            if n<-1:continue
            h[8]+=h[10]
            h[18]+=h[17]
            for j in (3,4,10,16,17):h[j]=0
            R[part,tuple(h)]+=v
    return clean(R)
def sides0():
    Z=MZV(8)
    F=alphabet(1)
    left={}
    for i,d in ((0,1),(1,-4),(2,4),(7,0),(8,-1),(18,-1)):
        add(left,F[i],eye(2)*d)
    N=zero(2);N[1,0]=1
    add(left,F[0],N);add(left,F[8],N,-1)
    C=join(Z.base,zero(1,Z.r))
    L=Stage(left,(0,4,1))
    D,C=L.advance(C,Z)
    right=sides(1,Z,True)[1]
    S=[([L],D,C),right]
    keys=tuple(sorted(set(D)|set(right[1])))
    return S,keys
def single(S,keys):
    L=Layer(S[0][0],(1,4,0))
    ix=[L.output[-1].lookup.get(k)for k in keys]
    def run(W):
        V=L(L.collect(W))
        return {j:(tuple(u[i]if i is not None else 0 for i in ix),f)for j,(u,f)in V.items()}
    return run
def evaluate(c,part=1,indices=(60,62,63)):
    idx=780+part
    tic=perf_counter()
    S,keys=sides0()
    R=face(c,part,indices)
    T=split(1,idx,R,S)
    print('start',len(R),len(T),[C.nrows()for st,D,C in S],flush=True)
    left=single(S[0],keys)
    right=run2(S[1][0],keys)
    Q0=Mat(cap,1);Q0[0,0]=1
    m=S[1][2].nrows()
    V=defaultdict(list)
    for it,(k,X)in enumerate(T.items()):
        A=left(X);B=right({k:Q0})
        for i,(d,p)in A.items():
            for j,(e,q)in B.items():
                g=trunc(p*q)
                if g:V[i*m+j].append((tuple(a+b for a,b in zip(d,e)),g))
        if it%12==11:print('term',it+1,round(perf_counter()-tic,2),flush=True)
    W=combine(V,keys)
    print('coalesced',len(W),sum(len(p)for d,p in W.values()),round(perf_counter()-tic,2),flush=True)
    if not W:return [sy.S.Zero]*9
    Y=Vertical(1,True,S,keys)
    T={'rows':[[j,k,[(tuple(map(int,i)),v)for i,v in p.terms()]]for j,(k,p)in W.items()]}
    B=Y.reduce(Y.apart(T))
    H=Horizontal(Y)
    print('vertical',len(B),H.n,H.ids,round(perf_counter()-tic,2),flush=True)
    rows=[[i,u,[[k,[[list(map(int,m)),str(v)]for m,v in P.terms()]]for k,P in X.items()]] for i,(u,X) in B.items()]
    F=coefs(H.reduce(H.apart(H.input(rows))))
    if not F:return [sy.S.Zero]*9
    print('horizontal',len(F),round(perf_counter()-tic,2),flush=True)
    (results/f'v20endFAhor_{idx}_1_{c}.json').write_text(json.dumps(F,separators=(',',':'))+'\n',encoding='utf8')
    formwords(idx,1,c,chart=H)
    return exact(idx,1,c)
if __name__=='__main__':
    import sys
    for a in sys.argv[1:]:print(evaluate(*map(int,a.split(','))),flush=True)
