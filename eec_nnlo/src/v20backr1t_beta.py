"""Exact in b on simplex beta sectors, retaining external dependence before Laurent integration."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_ibp import *
from v20rvjet_rat import R,b,poch,Series
from math import prod
from collections import defaultdict
Z=Ctx.get(('X','Y','b'))
x,y,g=Z.gens()
XY=(x,y,1-x,1-y)
LO=-5
HI=3
betapath=results/'v20backr1t_beta.jsonl.gz'
def join(D,k,p,P):
    if not P:return
    if k in D:
        q,V=D[k];r=tuple(map(min,zip(p,q)))
        P=P*mon(XY,sub(p,r))+V*mon(XY,sub(q,r));p=r
    D[k]=p,P
def trim(p,P):
    if not P:return p,P
    e=list(p)
    for i,v in enumerate(XY):
        while True:
            Q,R=divmod(P,v)
            if R:break
            e[i]+=1;P=Q
    return tuple(e),P
def each(P):
    rows=defaultdict(dict)
    for v,q in P.terms():
        h=tuple(map(int,v));rows[h[3:]][h[:3]]=q
    for u,t in rows.items():yield u,Z.from_dict(t)
@cache
def gamma0(L,n,m,r):
    # Remove the shared Gamma(1-b)Gamma(1+b)^2/Gamma(1+2b)
    return poch(L,-1)*poch(n-L,1)*poch(m-L,1)/poch(n+m+r-2*L,2)
@cache
def unit(n,m,L):
    forcode=[]
    for s in range(2):
        d=m if not s else n
        t=n if not s else m
        vals=[]
        for j in range(d+1):
            a=(m-j if not s else j)+1-L
            r=R(comb(d,j)*(-1)**(j+s*(m+1))*factorial(t))
            r/=prod((a+u+b for u in range(t+1)),start=R(1))
            vals.append((j,r))
        forcode.append(tuple(vals))
    return tuple(forcode)
def sector(L,U,I,d):
    if d is None:return [(zero4,zero4,[(Z.constant(1),R(1))])]
    n,m=(U[i]for i in I)
    a=[]
    for s,t in enumerate(unit(n,m,L)):
        p=[0]*4;p[d^2]=-n-m-1
        p[d]=s*(1-L+m)
        w=[0]*4;w[d]=s
        a.append((tuple(w),tuple(p),[(XY[d]**j,c)for j,c in t]))
    return a
def series(Qr,lo=LO,hi=HI):
    if not Qr:return Z.constant(0)
    i=next(j for j,z in enumerate(Qr.v.coeffs())if z)
    assert Qr.val()>=lo
    z=Series(Qr.u.coeffs(),prec=hi+i+1)/Series(Qr.v.coeffs()[i:],prec=hi+i+1)
    return Z.from_dict({(0,0,j-i-lo):q for j,q in enumerate(z.coeffs())if q and j-i<=hi})
@lru_cache(8192)
def block(G,L,U):
    z,I,r,J,s,S=G
    n=sum(U[i]+1 for i in I);m=sum(U[i]+1 for i in J);t=sum(U[i]+1 for i in S)
    h=gamma0(L,n,m,t)*prod(factorial(U[i])for i in S)
    V=sector(L,U,J,s)
    out=[]
    for w,p,R1 in sector(L,U,I,r):
        for v,q,R2 in V:
            k=add(z,add(w,v))
            assert max(k)<=1
            a=add(tuple(-L*i for i in z),add(p,q))
            P=sum((A*B*series(h*u*y)for A,u in R1 for B,y in R2),Z.constant(0))
            out.append((k,a,P))
    return tuple(out)
def cut(P,high=HI-LO):
    return Z.from_dict({tuple(map(int,t)):w for t,w in P.terms()if int(t[2])<=high})
def beta(path=ibppath):
    data={};t0=time.monotonic()
    for n,(_,c,_,M,L,p,P)in enumerate(iter_raw(path)):
        if direction(M) is not None:continue
        G=graph(M)
        for u,W in each(P):
            for k,a,Q0 in block(G,L,u):
                join(data,(c,k),add(p,a),W*Q0)
        if n%100==0:print(n,len(data),block.cache_info(),round(time.monotonic()-t0,2),usage(),flush=True)
    for (c,k),(p,P)in sorted(data.items()):
        p,P=trim(p,cut(P))
        if not P:continue
        print('beta',c,k,p,len(P),min(int(t[2])for t in P.monoms())+LO,flush=True)
        yield [c,k,p,[[list(map(int,j)),str(w)]for j,w in P.terms()]]
def readbeta(path=betapath):
    with gzip.open(path,'rt',encoding='utf8')as stream:
        for line in stream:
            c,k,p,t=json.loads(line)
            yield c,tuple(k),tuple(p),Z.from_dict({tuple(j):Q(w)for j,w in t})
if __name__=='__main__':
    if len(sys.argv)==1:save_lines(betapath,beta())
    else:save_lines(results/'v20backr1t_trial_beta.jsonl.gz',beta(results/'v20backr1t_trial_ibp.jsonl.gz'))
