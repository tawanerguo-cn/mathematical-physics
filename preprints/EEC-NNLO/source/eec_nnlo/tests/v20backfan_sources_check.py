"""Check complete Taylor sources against the unsplit invariant products over a prime field."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20input import results,getlines
from v20backrad_three import L,E,shift
from v20backfan_same import mu
from v20backfan_split import edges
from fractions import Fraction
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
import time,json,gzip,numpy as np
M=10000019
b=1;eta=2
@lru_cache(None)
def mod(q):
    y=Fraction(q)
    return y.numerator*pow(y.denominator,-1,M)%M
def pow0(x,n):
    if not n:return (1,0,0)
    v,g,t=x
    a=pow(int(v),int(n),M)
    u=g*pow(v,-1,M)%M
    return a,a*n*u%M,a*(n*t*pow(v,-1,M)+n*(n-1)//2*u*u)%M
def mul(a,z):
    return tuple(sum(a[j]*z[i-j]for j in range(i+1))%M for i in range(3))
def inv(x):return pow(x,-1,M)
def geom(split):
    t=((2,3),(-2,1),(1,-4))
    assert tuple(map(sum,zip(*t)))==(1,0)
    l=2;r=3;p=5
    X,Y,Z=[sum(k*k for k in j)for j in t]
    f,g,h=[2*sum(k*j for k,j in zip(u,v))for u,v in combinations(t,2)]
    U=[None]+[(0,x*inv(v)%M,0)for x,v in zip((X,Y,Z),(l,l*r,p))]
    V=[None,(l,0,0),(l*r,0,0),(p,0,0)]
    if split:U[3],V[3]=V[3],U[3]
    G={(1,2):f,(1,3):g,(2,3):h}
    S={17:(1,0,0)}
    for i in (1,2,3):
        S[1+(1<<i)]=U[i]
        S[16+(1<<i)]=V[i]
        for j in range(i+1,4):
            S[(1<<i)+(1<<j)]=tuple((x+y-z)%M for x,y,z in zip(mul(U[i],V[j]),mul(U[j],V[i]),(0,G[i,j],0)))
    H={j:tuple(sum(r)%M for r in zip(*(v for k,v in S.items()if j&k==k)))for j in range(3,32)if j.bit_count()>1}
    H[32]=tuple(sum(r)%M for r in zip((1,0,0),*V[1:]))
    H[33]=tuple(sum(r)%M for r in zip((1,0,0),*U[1:]))
    leading={k:int(not v[0])for k,v in H.items()}
    norm={k:(v[1],v[2],0)if leading[k]else v for k,v in H.items()}
    E0=Y+r*X+l*(Y-r*f+r*r*X)
    W=[X,Y,Z,f,g,h,l,r,1+l,1+l*r,1+r,1+l+l*r,E0,Y-r*f+r*r*X,p,1+p]
    if not split:W=[norm[m][0]for m in mu]
    return leading,norm,W

def check():
    t0=time.time()
    tables={g:geom(g)for g in (False,True)}
    main=Counter()
    for i,(e,R)in enumerate(getlines('RR')):
        rows=tuple(dict.fromkeys(t[2]for t in R))
        m=np.frombuffer(''.join(rows).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        coefficients=None
        for split,(low,F,W)in tables.items():
            for z in (L if split else [(2,3,4)]):
                if split and z[0]>z[1]:continue
                for mirror in (0,1):
                    a,Q=shift(e,z,mirror)
                    nm=m[:,a];ids=[(1<<u)+(1<<v)for u,v in E]
                    dw=sum(low[w]for w in Q)-nm@np.array([low[w]for w in ids])
                    selected=np.flatnonzero(dw>=2)
                    if not len(selected):continue
                    if coefficients is None:
                        coefficients=defaultdict(Counter)
                        for c,j,v,num,den in R:coefficients[v][c]+=num*inv(den)*pow(b,j,M)
                    D=(1,0,0)
                    for w in Q:D=mul(D,pow0(F[w],-1))
                    fac={}
                    for k in (2,3):
                        u=-k-1-2*b
                        T=mul(pow0(F[32],u-(0 if split else eta)),pow0(F[33],u-(eta if split else 2*eta)))
                        fac[k]=mul(T,D)
                    for n in selected:
                        v=(1,0,0)
                        for j in np.flatnonzero(nm[n]):
                            v=mul(v,pow0(F[ids[j]],int(nm[n,j])))
                        for k in range(2,min(3,int(dw[n]))+1):
                            coeff=mul(v,fac[k])[int(dw[n])-k]
                            if not split:
                                # The common (1+V) weight is left outside the same-side compiler.
                                coeff=coeff*pow(F[32][0],k+1+2*b+eta,M)%M
                            else:
                                # The pair and singleton Euler kernels carry these shifted powers.
                                coeff=coeff*pow(F[32][0],2*b,M)*pow(F[33][0],2*b+eta,M)%M
                            for c,q in coefficients[rows[n]].items():main[split,k,c]=(main[split,k,c]+coeff*q)%M
        if (i+1)%150==0:print(i+1,round(time.time()-t0,1),flush=True)
    for split,(lo,F,W) in tables.items():
        label='split'if split else 'same'
        out=Counter()
        for row in map(json.loads,gzip.open(results/f'v20backfan_{label}.jsonl.gz')):
            k,*_,c,j,p,v=row
            y=pow(eta,j,M)*sum(mod(x)*pow(b,n,M)for n,x in enumerate(v))%M
            for x,z in zip(W,p):
                if z:y=y*pow(x,z,M)%M
            out[split,k,c]=(out[split,k,c]+y)%M
        print(label,len(out),round(time.time()-t0,1),flush=True)
        for key,x in main.items():
            if key[0]==split:assert x==out[key],(key,x,out[key])
    obj=dict(modulus=M,b=b,eta=eta,rows=[[int(f),k,c,z]for (f,k,c),z in sorted(main.items())])
    (results/'v20backfan_sources_check.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()
