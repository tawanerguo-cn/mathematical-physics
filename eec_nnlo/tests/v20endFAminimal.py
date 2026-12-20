"""Scalar angular branch of the 660 probe. Drop passive letters and projected rows."""
from v20endFAprobe import *
from v20endFApolered import systems,sides,split,fast,poly,combine,trunc,pp,results,json
from v20endFAvert import Vertical
from v20endFAhor import Horizontal,coefs
from v20endFAword import formwords
from v20endFApoleexact import run as evaluate
def construct(case=0):
    Z=MZV(6)
    S=[]
    F=alphabet(case)
    for (D,C),path,omit in zip(connections(case,Z,False),((0,2,4,1),(5,3,4,1)),((16,),(11,))):
        D={k:Mat([[v[0,0]]])for k,v in D.items()if k not in {fkey(F[i])for i in omit}}
        C=Z.base
        tab=[]
        for j in range(2):
            H=Stage(D,path[j:])
            D,C=H.advance(C,Z)
            tab.append(H)
        S.append((tab,D,C))
        print('side',C.nrows(),[str(pp(k))for k in D],flush=True)
    return S,tuple(sorted(set(S[0][1])|set(S[1][1])))
def reduce(idx=660):
    S,keys=construct()
    case=0
    F=alphabet(case)
    R=raw(idx,4,0)
    P=defaultdict(zero0)
    for (j,x),u in R.items():
        assert j==0
        assert x[16]>=0
        for i in range(x[16]+1):
            h=list(x)
            h[16]=0
            h[0]+=i
            h[4]+=x[16]-i
            P[0,tuple(h)]+=u*comb(x[16],i)
    T=split(case,idx,P,S)
    Q0=Mat(cap,1)
    Q0[0,0]=1
    V=defaultdict(list)
    size=S[1][2].nrows()
    for key,X in T.items():
        W={key:Q0}
        for L in S[1][0]:W=fast(W,L)
        B=poly(W,S[1][1],keys)
        X={k:Mat([[M[i,0]]for i in range(cap)])for k,M in X.items()}
        for L in S[0][0]:X=fast(X,L)
        A=poly(X,S[0][1],keys)
        for j,(u,p)in A.items():
            for k,(v,q)in B.items():
                g=trunc(p*q)
                if g:V[j*size+k].append((tuple(m+n for m,n in zip(u,v)),g))
    H=combine(V,keys)
    out=dict(index=idx,case=case,color=4,keys=[str(pp(k))for k in keys],
             rows=[[j,d,[[list(map(int,m)),str(c)]for m,c in P.terms()]]for j,(d,P)in H.items()])
    print('poly',len(H),sum(len(p) for d,p in H.values()),flush=True)
    return S,keys,out
if __name__=='__main__':
    idx,ref=probe(0)
    S,keys,D=reduce()
    V=Vertical(0,False,S,keys)
    H=Horizontal(V)
    R=V.reduce(V.apart(D))
    data=[[i,u,[[k,[[list(map(int,m)),str(v)]for m,v in P.terms()]]for k,P in X.items()]] for i,(u,X) in R.items()]
    W=H.reduce(H.apart(H.input(data)))
    idx=702
    (results/f'v20endFAhor_{idx}_0_4.json').write_text(json.dumps(coefs(W)),encoding='utf8')
    table=formwords(idx,0,verbose=False,chart=H)
    evaluate(idx,0)
