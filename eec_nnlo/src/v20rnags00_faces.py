"""Contract the exact flat direction of N=(0,4,5,7,15) after the angular Taylor expansion."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00 import *
from v20rmv_pinch import parent,mask,Qctx,packface
from flint import fmpq as Q
from functools import lru_cache
from math import factorial,comb
from collections import defaultdict
weights={1:(1,-1),2:(5,1),3:(0,-1)}
def integral(nu,p,j):
    """Primitive vanishing at alpha_p=0. Return its negative flux through alpha_j=0."""
    k=6-p-j
    m,n,d=nu[p],nu[j],nu[k]
    ip,sp=weights[p]
    ij,sj=weights[j]
    ik,sk=weights[k]
    for h in range(d+1):
        shift=[0]*8
        shift[ij]=n+1;shift[ik]=h;shift[ip]=-n-1-h
        a=list(nu);a[p]=m+n+h+1;a[j]=0;a[k]=d-h
        coef=Q(factorial(m)*factorial(n+h)*comb(d,h),factorial(m+n+h+1))
        coef*=(-sj*sp)**(n+1)*(-sk*sp)**h
        yield tuple(shift),tuple(a),coef
@lru_cache(None)
def instructions(nu,p,j):
    return tuple(integral(nu,p,j))
def transform(D,p,targets,fold=False):
    """targets are the selected faces of the original pentagon."""
    out={}
    for a,(lo,V)in D.items():
        assert not any(lo[8:])
        by=defaultdict(lambda:defaultdict(Q))
        for r0,v in V.terms():
            r=tuple(map(int,r0));nu=r[8:13]
            base=tuple(x+y for x,y in zip(r[:8],lo))
            for j in targets:
                for shift,mu,c in instructions(nu,p,j):
                    m=tuple(i+d for i,d in zip(base,shift))
                    t=j
                    if fold and j==1:
                        t=3
                        m=tuple(m[i]for i in (1,0,2,4,3,5,7,6))
                        mu=mu[::-1]
                    by[t][m+mu+(r[-1],)]+=c*v
        for t,B in by.items():
            B={k:v for k,v in B.items()if v}
            if not B:continue
            base=tuple(map(min,zip(*(k[:8]for k in B))))+(0,)*5
            G=Qctx.from_dict({tuple(x-y for x,y in zip(k[:8],base))+k[8:]:v for k,v in B.items()})
            out[t,a]=base,G
            report('face',t,a,len(G))
    return out

def invariant_parent(D,targets):
    """The coefficient of z^0 in group 71 is already constant along the fibre."""
    X=list(Qctx.gens())
    x,y,P=X[0],X[1],X[5]
    sub=X.copy();sub[5]=x+y
    out={}
    for a,(lo,V)in D.items():
        assert not any(lo[8:])
        test=-y*V.derivative(9)+P*V.derivative(10)-x*V.derivative(11)
        assert not test.compose(*sub),('nonconstant',a)
        v=list(lo);v[1]-=1
        for j in targets:
            h=V.subs({str(X[8+j]):0})*X[9]*(P if j==2 else -x)
            if h:out[j,a]=tuple(v),h
    return out

def reduce_one(group,c,n,p,faces,fold=False,impl='strong',start=True):
    N,E=list(groups())[group]
    T=cached(N,E,group)
    sub={k:v for k,v in T.items()if k[0]==c and k[1][0]<=n}
    del T
    Y=parent(N,sub,n)
    report('before contraction',group,c,n)
    direct=group==71 and p==1 and not fold
    D=invariant_parent(Y,faces)if direct else transform(Y,p,faces,fold)
    for j in sorted(set(j for j,_ in D)):
        M=mask(N,j);plan=best(M,E)
        B,A=packface(N,E,j,D,plan[2])
        tag=f'v20rnags00_{group}_{c}_{n}_p{p}f{j}a{int(fold)}'
        report('packed',tag,M,plan,len(A))
        if not start:continue
        ans,prof=push(B,A,plan[-1],tag+('_flat'if direct else ''),impl)
        atomic(work/(tag+'.json'),dict(group=group,color=c,n=n,p=p,face=j,fold=fold,plan=plan,profile=prof,b=ans))
        report('done',tag,ans)
        cacheclear();gc.collect()
if __name__=='__main__':
    import sys
    for q in sys.argv[1:]:
        group,c,n,p,active,fold,run=map(int,q.split(','))
        reduce_one(group,c,n,p,tuple(map(int,str(active))),bool(fold),start=bool(run))

