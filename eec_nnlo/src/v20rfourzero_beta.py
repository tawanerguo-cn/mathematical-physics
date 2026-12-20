"""Analytic alpha3,alpha4 integration for group 62. No two-ray transports."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero import *
from v20rayform import fkey,ring,plus,times
from v20rvjet_rat import R,b,gamma
from math import comb,factorial,prod
from functools import lru_cache
from collections import Counter
def charts():
    f,t,p,a,d,c,e=ring().gens()[:7]
    A=1+f+a;H=1+a+d;B=p*A+(1+f)*H;Y=p*A+(1+t)*(1+f)*H
    F=e*B*(1+t)+c*p*A*t
    X=Set(map(fkey,(f,t,p,a,d,c,e,1+f,1+t,1+p,H+c+e,F)))
    factors=[f,t,p,a,d,1+f,1+t,1+p,H,B,A,Y]
    Y0=Set(map(fkey,factors))
    def system(R0):return {fkey(k):Mat([[q]])for k,q in zip(factors,R0)}
    G=[system(r)for r in ((2,1,4,0,0,-5,-2,-6,-1,1,0,0),(2,2,5,0,0,-5,-3,-6,-1,0,1,0))]
    omit=tuple(X.lookup[fkey(w)]for w in (c,e,H+c+e,F))
    links=[(i,Y0.lookup[k])for i,k in enumerate(X.keys)if i not in omit]
    h=Y0.product([(H,1)])[1]
    den=[(1+f,-1),(1+p,-1)]
    D=Y0.product(den+[(1+t,-1)])[1]
    Z=Y0.product(den+[(1+t,-1),(Y,1)])[1]
    R0=Y0.product(den+[(B,1)])[1]
    R1=Y0.product(den+[(1+t,-1),(p,1),(t,1),(A,1)])[1]
    def axes(k):
        w=[0]*Y0.n
        for i,j in links:w[j]=k[i]
        return tuple(w)
    @lru_cache(None)
    def pair(n,m,h0,U):
        l=n+m+2
        q,g=gamma(((l-U,1),(U-h0-l,1)),((-h0,2),))
        pre=plus(times(h,l-U+h0),plus(times(D,U),times(Z,1-l)))
        terms=[]
        for r,(i,j)in enumerate(((n,m),(m,n))):
            for k in range(j+1):
                denom=prod((b+1+k-U+v for v in range(i+1)),start=R(1))
                f=q*b**2*factorial(i)*comb(j,k)*((-1)**(m+k+r))/denom
                assert f.val()>=0
                t=f.series(8)
                M=Series([Q(str(t.get(u,0)))for u in range(9)],prec=9)
                P=plus(pre,plus(times((R0,R1)[r],i+1+k-U),times((R1,R0)[r],j-k)))
                terms.append((r,P,M))
        return terms
    def reduce(A):
        out=[{},{}]
        for k,x in A.items():
            n,m,h0,e=(k[i]for i in omit)
            y=axes(k);v=Series(x.entries(),prec=9)
            for r,T,Y in pair(n,m,h0,-e):
                t=plus(y,T);w=out[r];d=v*Y
                w[t]=w[t]+d if t in w else d
        return [{t:Mat(9,1,[x[j]for j in range(9)])for t,x in d.items()if x.length()}for d in out]
    return X,G,reduce
def effective(col,n):
    N,E,ids,plan=params()
    X,G,reduce=charts();assert X.keys==Pack(N,E,0,8).X.keys
    A=restore(root/f'pack_{col}_{n}.gz')
    Y=reduce(A)
    status('Beta projection',col,n,len(A),list(map(len,Y)))
    return G,Y
def project(col,n):
    G,Y=effective(col,n)
    order=params()[-1][-1][2:]
    T=defaultdict(lambda:s.S.Zero)
    for k,(D,A)in enumerate(zip(G,Y)):
        base=tag(col,n,'beta'+str(k));dest=base.with_suffix('.json')
        if not dest.exists():
            V,profile=push62(D,A,order,base,'split',two_done=True)
            save(dest,[V,profile])
        V,profile=load(dest)
        for j,q in V.items():T[int(j)]+=s.sympify(q)
        cacheclear();gc.collect()
    ans={str(k):str(z)for k,v in T.items()if(z:=s.expand(v))}
    ref=tag(col,n,'front').with_suffix('.json')
    if ref.exists():
        V,_=load(ref)
        assert all(not s.expand(s.sympify(ans.get(j,'0'))-s.sympify(V.get(j,'0')))for j in set(ans)|set(V)),(col,n,ans,V)
        status('agrees',col,n)
    return ans
if __name__=='__main__':
    i,j=map(int,sys.argv[1:3])
    if 'project' in sys.argv:print(project(i,j))
    else:G,Y=effective(i,j)
