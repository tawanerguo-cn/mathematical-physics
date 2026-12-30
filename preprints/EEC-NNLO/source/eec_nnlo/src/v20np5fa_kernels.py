"""Fixed diagonal colour order a-i-j-k-b of the five-parton annihilation tree."""
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations,permutations
from math import prod
from pathlib import Path
import json
import v9factor as t
import v9soft as sf
from pure5_archive import kernels
root=Path(__file__).resolve().parents[1]
res=root/'results';work=root/'build/v20np5fa'
def save(label,data):
    work.mkdir(parents=True,exist_ok=True)
    tmp=work/(label+'.partial')
    tmp.write_text(json.dumps(data,indent=1,ensure_ascii=False)+'\n',encoding='utf8')
    tmp.replace(res/('v20np5fa_'+label+'.json'))
def load(label):return json.loads((res/('v20np5fa_'+label+'.json')).read_text(encoding='utf8'))
@lru_cache(None)
def archive():return kernels()[0][0]
def blocks(perm):
    den0,rows=archive()
    zero=t.C.constant(0)
    @lru_cache(None)
    def mask(a):return sum(1<<perm[int(i)-1]for i in a)
    @lru_cache(None)
    def mass(a):
        return sum((t.C.gen(t.edge(perm[int(i)-1],perm[int(j)-1]))for i,j in combinations(a,2)),zero)
    tmp=defaultdict(lambda:zero)
    for den,num in rows:
        E=tuple(sorted(mask(a) for a,j in den for _ in range(j)))
        val=sum((c*prod((mass(a)**int(j)for a,j in p),start=t.C.constant(1))for c,p in num),zero)
        tmp['diag',0,E]+=val/(4*den0)
    return tmp
def triple(fl):
    # Ordered q,i,j || P or i,j,k || P. In both cases the internal edges are a,c.
    assert fl in ('q','g')
    perm=(0,3,1,2,4) if fl=='q' else (3,4,0,1,2)
    raw=blocks(perm)
    p,d=t.clear(t.factor(t.extract(raw)['diag']))
    g=p.gcd(d);p/=g;d/=g
    p,den=t.avg(p)
    p=p.subs({10:0});d=d*den.subs({10:0})
    H,J,K=(t.H,t.J,t.K) if fl=='q' else (t.K,t.H,t.J)
    p*=J*K;d*=2*H*(H+J+K)+J*J+K*K
    g=p.gcd(d);p/=g;d/=g
    assert all(not any(ex[:2]+ex[7:])for w in [p,d]for ex,k in w.terms())
    V=list(t.T.gens());V[3]=1-t.a-t.c
    p=p.compose(*V);d=d.compose(*V)
    g=p.gcd(d);p/=g;d/=g
    print(fl,'length',len(p),len(d),'den',[(str(x),int(h))for x,h in d.factor()[1]],flush=True)
    return p,d
def soft(adj=True):
    # For the common gap a-i-j-k, move i,j to 0,1. For distinct gaps move i,k there.
    raw=blocks((2,3,0,1,4) if adj else (2,3,0,4,1))
    low=defaultdict(lambda:t.C.constant(0))
    for (_,_,E),p in raw.items():
        k=sum(sf.degree(m)for m in E)
        if k<4:continue
        assert all(sum(e[:7])+e[0]>=k-4 for e,w in p.terms()),E
        low[E]=t.C.from_dict({e:w for e,w in p.terms()if sum(e[:7])+e[0]==k-4})
    N,M=sf.combine(low)
    D=prod(sf.mass(m)**k for m,k in M.items())
    H,A,B=map(sf.mass,(12,20,24))
    T=2*H*(H+A+B)+A*A+B*B
    u,v,w,z=map(sf.mass,(5,6,17,18));U=u+v;V=w+z
    r=sf.mass(3)
    if adj:
        # m=x(1-y), d=r A/(UV), delta=x-y. Kernel in units (A/UV)^2.
        # 2*(1/m+((2+delta)/m-4)/d+delta^2/d^2)
        delta=u*z-v*w
        p=2*(A*A*U*V*r*r+A*((2*U*V+delta)*U*V-4*u*z*U*V)*r+delta**2*u*z)
        q=U**2*V**2*u*z*r*r
    else:
        p=4*A*B;q=u*w*z*sf.mass(10)
    ok=N*A*B*q==T*p*D
    print('soft',adj,len(N),len(D),'ok',ok,flush=True)
    if not ok:
        pt=list(range(1,11))
        print('ratio',[(N*A*B*q)(*pt)/(T*p*D)(*pt)],flush=True)
    return ok
if __name__=='__main__':
    a=soft(True);d=soft(False)
    vals={fl:list(map(str,triple(fl)))for fl in ('q','g')}
    assert a and d
    save('kernels',vals)
