"""Independent exact Cartesian checks of the Taylor projections before Riesz integration."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(910)
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
from math import prod
from flint import fmpq as Q,fmpq_poly as P
from v20backfan_four import groups,series,edges,alphabet
from v20input import results
import json

def check(dim,point):
    h=Q(dim,2);b=h-1
    A,P0,D0,U0,V0,c,s=map(Q,point)
    a,p,D,U,V=[v*v for v in (A,P0,D0,U0,V0)]
    B=1+a;C=1+p;J=1+B*U;K=D+C*V
    R=a+p*D+2*A*P0*D0*c
    coords=[a,p,D,U,V,B,C,J,K,R]
    assert len(coords)==len(alphabet) and c*c+s*s==1
    @lru_cache(None)
    def mon(v):return prod(x**k for x,k in zip(coords,v))
    # exact vectors for the extra spectator, including both signs
    states=[]
    t=P([0,1])
    for j,eps in product(range(dim),(1,-1)):
        d=eps*int(j==0)
        e=eps*(c if j==0 else s if j==1 else 0)
        u=[0,0,t*t,P([p]),t*t*U]
        v=[0,0,P([a]),t*t*D,t*t*V]
        dots={12:t*t*A*P0*D0*c,20:t**3*A*U0*V0*d,24:t**3*P0*D0*U0*V0*e}
        g={3:P([1])}
        for i in (2,3,4):
            g[1+(1<<i)]=u[i];g[2+(1<<i)]=v[i]
            for k in range(2,i):
                m=(1<<k)+(1<<i)
                g[m]=u[i]*v[k]+v[i]*u[k]-2*dots[m]
        g[21]=g[5]+g[17]+g[20]
        g[26]=g[10]+g[18]+g[24]
        S=sum(g[m]for m in edges)
        q=sum(u[i]*v[i]for i in (2,3,4))+2*sum(dots.values())
        assert S[0]==B*C and q[2]==R
        for m in (11,7,13,14,19,22,25,28,15,23,27,29,30):
            g[m]=sum(g[y]for y in edges if y&m==y)
        g[31]=S/(B*C);g[32]=q/R
        state={}
        for m,f in g.items():
            lo=next(i for i,x in enumerate(f)if x)
            z=f[lo];lin=f[lo+1]/z
            state[m]=lo,z,lin,f[lo+2]/z-lin*lin/2
        states.append(state)
    table=defaultdict(Q);ncheck=Counter()
    @lru_cache(None)
    def check_one(key,n,delta):
        counts=Counter(dict(key))
        ref=sum((poly(b)*mon(vec)/h for vec,poly in series(counts,n,n-3-delta)),Q(0))
        vals=[]
        powers={**counts,31:-3+b*0+n-b,32:-1-n-4*b}
        for state in states:
            lo=0;g=Q(1);x=Q(0);y=Q(0)
            for m,wt in powers.items():
                l,z,r1,r2=state[m]
                if m<31:
                    g*=z**wt
                    lo+=wt*l
                x+=wt*r1;y+=wt*r2
            assert lo==2*delta
            vals.append(g if n==3+delta else g*(y+x*x/2))
        assert ref==sum(vals)/len(vals),(key,n,delta,ref,sum(vals)/len(vals))
        ncheck[n,delta]+=1
        return ref
    for i,perm,col,delta,counts,f in groups():
        key=tuple(sorted((m,cnt)for m,cnt in counts.items()if cnt))
        for n in range(3+delta,1):
            val=check_one(key,n,delta)
            table[col,n]+=f(b)*val
    return dict(dim=dim,point=[str(y)for y in point],terms=sorted([*k,v]for k,v in ncheck.items()),
                witness=sorted([*k,str(v)]for k,v in table.items()))
if __name__=='__main__':
    d=[check(2,[2,3,4,5,6,Q(3,5),Q(4,5)]),check(3,[3,1,2,4,3,Q(-5,13),Q(12,13)])]
    for q in d:print(q)
    (results/'v20backfan_cartesian.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
