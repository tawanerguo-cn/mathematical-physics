"""Resolve the second collinear projection of the five-leg single lift by emitter and spectator."""
from v10match import s,F,N,f,parts,mp,projection,root,json,names,model
from v11residual import series,pts,np
from functools import lru_cache
q,g,p,r,t,d,v,T,H,A=s.symbols('q g p r t d v T H A')
mom=(q,g,p,r,t,d,v,T,H,A)
basis=[F**2,F*N,N**2,F*f,N*f]
def unpack(expr):
    row=s.Poly(s.cancel(expr),F,N,f)
    a=[row.coeff_monomial(i) for i in basis]
    assert s.cancel(expr-sum(j*k for j,k in zip(basis,a)))==0
    return a
# Columns: original charge Q, emitting daughter P, companion C, unweighted/weighted moments
paths=[(F,F,N,F*q,F*r),(F,N,F,F*q,F*t),(N,N,N,2*N*g,2*N*d),(N,F,F,2*f*p,2*f*v)]
def edge(i,j):return (2*F-N,H) if i!=2 and j!=2 else (N,A)
def D(i):return F*q if i==F else N*g+f*p
@lru_cache(None)
def algebra():
    same=inside=outside=other=otherS=0
    for j,Q in enumerate([F,F,N]):
        U=sum(s.prod(edge(j,i))for i in range(3) if i!=j)
        for Q0,P,C,Y,Z in paths:
            if Q0!=Q:continue
            lam=(Q+P-C)/(2*Q)
            same+=D(P)*Y*T
            inside+=(P+C-Q)*Y*T/4
            outside+=lam*Z*U/2
        for i in range(3):
            if i==j:continue
            l=3-i-j
            k,m=edge(i,l)
            B=F*(r+(t-r)*N/(2*F)) if j!=2 else N*d+f*v
            otherS+=(k*m*D(Q)+s.prod(edge(i,j))*B)/2
            other+=D(Q)*D(F if i!=2 else N)*T
    total=inside+outside+otherS
    # Independent v10 mixed identity before evaluation of any moments
    ref=model(*mom)
    assert all(s.cancel(x-y)==0 for x,y in zip(unpack(total),ref[:5]))
    assert all(s.cancel(x-2*y)==0 for x,y in zip(unpack(other),ref[5:]))
    assert s.cancel(same+other-T*((2*F*q+N*g)*(2*F*q+2*D(N))+4*F*q*f*p))==0
    return {key:unpack(z) for key,z in [('internal',inside),('external',outside),('disjoint_soft',otherS),('same_reg',same),('disjoint_reg',other)]}
@lru_cache(None)
def evaluator():
    return s.lambdify(mom,sum(algebra().values(),[]),'mpmath',cse=True)
def evaluate(z,e):
    b=-e
    a=projection(z,e)
    s0=a((0,0,0));s1=a((1,0,0));s2=a((0,1,0))
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    return [k*k*b**(1+(i>=15))*x for i,x in enumerate(evaluator()(*parts(b),s0,s1,s2))]
def angle(z):
    mp.dps=37
    arr=series(lambda e:evaluate(mp.mpf(str(z)),e),n=20,r='.014').reshape(5,5,5)
    ref=pts('v10match')[z]['colors']
    def err(a,key):
        y=np.array([ref[c][key] for c in names],float)
        return float(np.max(abs(a-y)/(1+abs(y))))
    a=err(sum(arr[:3]),'mixed');d=err(arr[4]/2,'independent')
    assert max(a,d)<1e-11
    print(z,a,d,arr[0,:,1],flush=True)
    return dict(v10_mixed=a,v10_independent=d,**dict(zip(algebra(),arr.tolist())))
if __name__=='__main__':
    from multiprocessing import Pool
    exact={k:list(map(str,v))for k,v in algebra().items()}
    zs=list(pts('v10match'))
    with Pool(3) as pool:res=pool.map(angle,zs)
    (root/'results/v14weld.json').write_text(json.dumps(dict(scope='Second collinear projection of S1 only. Native upper bound, v10 endpoint prescription. First 3 rows times k^2/b^3, last two times k^2/b^2. Multiply outer F.',colors=names,exact=exact,variable='epsilon',powers=list(range(-4,1)),points=dict(zip(zs,res))),indent=1)+'\n')
