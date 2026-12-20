"""Exact t transport, reduced to tangential words of weight at most six."""
import gzip,json
from time import perf_counter
from collections import defaultdict,Counter
from functools import lru_cache
from v20jetone_exact import periods,expgen,mult,kernel
from v20input import results
from flint import fmpq as Q
import sympy as s

def top(G,N):
    D={}
    for k in (0,1):
        for secondary in (0,1):
            rho=k+(5 if secondary else -2)
            A=s.diag(4,-4);B=(1+k)*s.eye(2);C=s.Matrix([[-rho,0],[1,1-rho]])
            v=s.Matrix([1,0])
            U=[[s.zeros(2,1)for _ in range(N+1)]for _ in range(3)]
            U[0][0]=v/4
            for n,i,M in kernel([B,A,C],G,N):U[0 if i==1 else 2][n]-=M*v
            for n in range(N+1):U[1][n]=-B.inv()*(A*U[0][n]+C*U[2][n])
            def gamma(j):
                z=(-1)**j-(-8)**j+2*(-rho)**j-(-2*rho)**j+k*((-1)**j+1)
                if secondary:return z+7**j+2*(-4)**j-2*3**j
                return z+(-7)**j
            norm=expgen(gamma,N)
            norm=mult(norm,[(-4*s.log(2))**j/s.factorial(j)for j in range(N+1)])
            for a in range(3):
                for i in range(1 if secondary else 2):
                    w=[s.expand(z[i]/(rho*(1 if i else 7)))for z in U[a]]
                    D[k,2 if secondary else i,a]=mult(w,norm)
    return D

def split(v):return [(q,Q(str(r)))for r,q in (e.as_coeff_Mul()for e in s.Add.make_args(v))if r]
def pack(G,N,L=None):
    H=top(G,N)
    coef={k:[split(v)for v in rows]for k,rows in H.items()}
    if L is None:
        with gzip.open(results/'v20jettwin_107_words.json.gz','rt',encoding='utf-8')as f:L=json.load(f)
    D=defaultdict(Q)
    for c,n,key,w,v in L:
        a=Q(v);word=tuple(w)
        for j,h in enumerate(coef[tuple(key)][:N+1-n-len(w)]):
            for t,z in h:D[c,n+j+len(w),word,t]+=a*z
    return {k:v for k,v in D.items()if v}

def save():
    N=6;tic=perf_counter();G=periods(N)
    C=pack(G,N)
    print('packed',len(C),round(perf_counter()-tic,2),flush=True)
    D=defaultdict(lambda:[[]for _ in range(N+1)])
    for (c,n,w,t),v in C.items():
        if any(j>=3 for j in w):
            p=s.Symbol('W'+''.join(map(str,w)))
        else:p=G(tuple((0,1,-1)[j]for j in w))
        D[c][n].append(s.Rational(str(v))*t*p)
    D={c:[s.Add(*w)for w in a]for c,a in D.items()}
    P=expgen(lambda j:-(-1)**j-(-2)**j,N)
    for a in (1,2):P=mult(P,[(-a)**j for j in range(N+1)])
    P=[8*x for x in P]
    B={c:mult(P,v)for c,v in D.items()}
    for c,V in sorted(B.items()):
        print('color',c,round(perf_counter()-tic,2))
        for i,v in enumerate(V):print(i-5,len(v.free_symbols),len(str(v)),str(v)[:150],flush=True)
    out=dict(index=107,I=[13,14],J=[13,14],b=B,epsilon={c:[(-1)**(j+1)*w for j,w in enumerate(v)]for c,v in B.items()},
             powers=list(range(-5,N-4)),colors=['FFF','FFA','FAA'],
             words='W is an ordered integral from 0 to 1 with tangential endpoints. 0,1,2 mean poles 0,1,-1. An interior 3 means dlog(t^2+t+1), a final 3 or 4 means 1/(t^2+t+1) or t/(t^2+t+1).')
    (results/'v20jettwin_107_exact.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':save()
