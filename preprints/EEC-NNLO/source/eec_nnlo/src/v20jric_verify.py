"""Verify a projected meromorphic identity pointwise on the *outer* axes.
The active axis is integrated symbolically. Series remain over Q through degree 7."""
import json
from collections import defaultdict
from math import prod,comb
from functools import lru_cache
from flint import fmpq as Q,fmpq_mat as Mat,fmpq_poly as Poly
from v20jric_seed import initialX,weights,results
from v20jric_push import readstage,pack,P
from v20rvjet_push import eye
def expr(p,pt):
    return sum(Q(v)*prod(t**int(n)for t,n in zip(pt,pw))for pw,v in p.terms())
def coeff(v,n):return comb(v,n)if v>=0 else (-1)**n*comb(n-v-1,n)
def verify(e,T,V,point):
    n=e.n;cap=8
    def form(p):
        z=p.derivative(e.var)
        assert not z.derivative(e.var)
        a=expr(z,point)
        k=expr(p,point)-a*point[e.var]
        return a,k
    roots=[]
    for p in e.poles:
        a,k=form(p)
        roots.append(-k/a)
    assert roots[0]==0 and len(set(roots))==len(roots)
    @lru_cache(None)
    def factor(i,n):
        a,k=form(P[i])
        if not a:return k**n,None
        r=-k/a
        if r not in roots:
            assert n>0
            roots.append(r)
        return a**n,roots.index(r)
    grouped=defaultdict(lambda:Mat(cap,n))
    for (p,k),S in T.items():
        z=Q(1);d=[]
        for i,h in p:
            v,j=factor(i,h);z*=v
            if j is not None:d.append((j,h))
        Y=grouped[tuple(sorted(d))]
        for l,v in enumerate(S.coeffs()):
            if v:Y[l,k]+=v*z
    def simple(w):
        h=sum(k for i,k in w)
        candidates=[(i,-k-1)for i,k in w if k<0]
        if h>=0:candidates.append((-1,h))
        for i,m in candidates:
            p=Poly([1])
            for j,k in w:
                if i==j:continue
                r,t=(Q(1),-roots[j]) if i<0 else(roots[i]-roots[j],Q(1))
                p*=Poly([coeff(k,l)*r**(k-l)*t**l for l in range(m+1)])
                p=Poly(p.coeffs()[:m+1])
            for l,v in enumerate(p.coeffs()):
                if v:yield ((0,m-l)if i<0 else(i,-m-1+l)),v

    work=defaultdict(lambda:Mat(cap,n))
    for w,Y in grouped.items():
        for k,v in simple(w):work[k]+=Y*v
    nxt=Mat(cap,e.d)
    S=sum(e.M,Mat(n,n))
    def shift(Y):return Mat([[0]*n]+Y.tolist()[:-1])
    @lru_cache(None)
    def edge(i,t,k):
        if t==0:return e.bound if k==0 else Mat(n,e.d)
        if k==0:return Mat(n,e.d)
        Q0=e.M[i]*edge(i,t,k-1)
        for d in range(1,t+1):
            U=sum((M*((-1)**(d-1)*(roots[i]-roots[j])**(-d))for j,M in enumerate(e.M)if i!=j),Mat(n,n))
            Q0+=U*edge(i,t-d,k-1)
        return Q0/Q(t)
    while work:
        i,h=max(work,key=lambda x:abs(x[1]+1))
        W=work.pop((i,h))
        if not W:continue
        if h==-1:
            if i!=e.pivot:
                assert W*(e.J[i]*e.B[i]-eye(n))==Mat(cap,n)
            nxt+=W*e.Y[i]
            continue
        # Row T solves T*((h+1)I+bA)=b W.
        A=e.M[i]if h<0 else S
        M=Mat(cap,n)
        for t in range(cap):M=(shift(W-M*A))/Q(h+1)
        for j,L in enumerate(e.M):
            if i==j:continue
            q=M*L
            if not q:continue
            for k,z in simple([(i,h+1),(j,-1)]):
                if k!=(i,h):work[k]-=q*z
        if e.endpoint is not None:
            du=e.endpoint-roots[i]
            if du:nxt+=M*e.bound*(du**(h+1))
            elif h<0:
                for k in range(cap):
                    nxt+=M*edge(i,-h-1,k)
                    M=shift(M)
    expected=Mat(cap,e.d)
    for (p,k),S0 in V.items():
        x=prod(factor(i,m)[0]for i,m in p)
        assert all(factor(i,m)[1]is None for i,m in p)
        for l,v in enumerate(S0.coeffs()):
            if v:expected[l,k]+=v*x
    if expected!=nxt:
        print('differences',[(i,j,str(z)[:120])for i,d in enumerate((expected-nxt).tolist())for j,z in enumerate(d)if z][:3])
        raise AssertionError(e.name)
    print('verified',e.name,cap*e.d,flush=True)
    return dict(axis=e.name,outputs=cap*e.d,terms=len(T),after=len(V),point=list(map(str,point)))

def run():
    G,Y=initialX()
    W=pack(weights(),1)
    data=[]
    for e in G:
        V=readstage(e)
        for point in [(Q(14,17),Q(3,4),Q(4,5),Q(2,7),Q(5,7),Q(1,3),Q(2))]:
            data.append(verify(e,W,V,point))
        W=V
    (results/'v20jric_p_verify.json').write_text(json.dumps(data,default=str,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
