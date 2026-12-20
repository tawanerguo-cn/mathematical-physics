"""Analytic alpha0/(alpha0+alpha1) integration for the final contracted face."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
from v20r00_chart import ring,order,facts,fkey,Mat
from v20rayform import Set,plus,times
from v20rvjet_rat import b,R,Q,Series
from math import comb,factorial,prod
from functools import lru_cache
@lru_cache(None)
def factor(a,h):
    # One b per primitive cancels the possible single pole.
    r=b*factorial(h)/prod((b+1-a+k for k in range(h+1)),start=R(1))
    assert r.val()>=0
    e=r.series(7)
    return Series([Q(str(e.get(k,0)))for k in range(8)],prec=8)
def idx0():
    f,t,p,r,d,e=ring().gens()[:6]
    A=1+f;B=1+t;C=1+p
    H=1+d+e
    F0=e*((A+p)*B+p*d)
    F1=f*p*t*d+e*(A*B*C+p*d)
    Delta=f*p*(t*d+B*e)
    assert F1==F0+Delta
    return f,t,p,r,d,e,A,B,C,H,F0,F1,Delta
def charts(w,E=()):
    f,t,p,r,d,e,A,B,C,H,F0,F1,Delta=idx0()
    W=pin.Pack((0,1,5,15),E,1,7)
    X=W.X
    cols=[X.lookup[fkey(u)]for u in [r,d,e,H+r,F0+r*(F1-e*p*d)]]
    if not w:
        # New x=1/C, y=p/(AC). The old f is A/p and old p is (A+p)/(fp).
        J=A+p
        old=[[(A,1),(p,-1)],[(t,1)],[(J,1),(f,-1),(p,-1)],[(d,1)],[(e,1)],
             [(J,1),(p,-1)],[(B,1)],[(A,1),(C,1),(f,-1),(p,-1)]]
        outH=[(H,1)]
        outF=[(e,1),(J,1),(A*B+d,1),(f,-1),(p,-1)]
        outD=[(A,1),(J,1),(t*d+B*e,1),(f,-1),(p,-2)]
        jac=[(A,1),(J,1),(f,-2),(p,-3)]
        axes=(2,0,5,4,1)
        y13=[(J,1),(A+f*p,1),(f,-1),(p,-2)]
        y14=[(J,1),(A,1),(f,-1),(p,-1)]
    else:
        # Old e=t*u makes the only positive collision occur in the last ray u.
        old=[[(u,1)]for u in (f,t,p,d,e,A,B,C)]
        old[4].append((t,1))
        outH=[(1+d+t*e,1)]
        outF=[(t,1),(e*A*B+p*(e*(B+d)+f*(d+B*e)),1)]
        outD=[(f,1),(p,1),(t,1),(d+B*e,1)]
        jac=[(t,1)]
        axes=(2,0,4,1,5)
        y13=[(A+f*p,1)]
        y14=[(A+p,1)]
    mapping=[(X.lookup[fkey(s)],u)for s,u in zip((f,t,p,d,e,A,B,C),old)]
    for g,u in [(A+f*p,y13),(A+p,y14)]:
        if fkey(g)in X.lookup:mapping.append((X.lookup[fkey(g)],u))
    assert len(mapping)+3==X.n
    D=Counter()
    for j,q in mapping+[(cols[3],outH),(cols[4],outF)]:
        slope=int(W.D[X.keys[j]][0,0])
        for g,n in q:
            for k,v in facts(g):D[k]+=n*v*slope
    for g,n in outD+jac:
        for k,v in facts(g):D[k]+=0
    D={k:Mat([[z]])for k,z in D.items()}
    Y=Set(D)
    def key(L):
        z,k=Y.product(L)
        assert z==1
        return k
    links=[(i,key(q))for i,q in mapping]
    yp=key(outF);yd=times(key(outD),-1);yh=key(outH);yj=key(jac)
    @lru_cache(None)
    def kernel(n,m,a):
        out=[]
        if not w:
            for j in range(m+1):
                h=n+j
                out.append((h,factor(a,h)*(comb(m,j)*(-1)**(n+1))))
        else:
            for j in range(n+1):
                h=m+j
                out.append((h,factor(a,h)*(comb(n,j)*(-1)**j)))
        return [(plus(times(yp,h+1-a),times(yd,h+1)),v)for h,v in out]
    def convert(T):
        out={}
        for k,x in T.items():
            n,q,v,h,u=(k[i]for i in cols)
            a=-u
            m=2*a-4-n-q-v-h
            assert n>=0 and m>=0,(k,n,m)
            z=plus(yj,times(yh,h))
            for i,v0 in links:
                if k[i]:z=plus(z,times(v0,k[i]))
            y=Series(x.entries(),prec=8)
            for e0,v0 in kernel(n,m,a):
                t0=plus(z,e0);q0=y*v0
                out[t0]=out[t0]+q0 if t0 in out else q0
        return {k:Mat(8,1,[p[j]for j in range(8)])for k,p in out.items()if p.length()}
    return D,convert,axes
def test(A,w,E=(),show=True):
    from v20rayaudit import audit
    from v20r00_chart import deg,reduce1,flags,split
    D,convert,axes=charts(w,E)
    T=convert(A)
    if not T:return D,{},axes
    K=frozenset(k for k in D if len(k)>1)
    val=audit(D,T,list(axes),False)
    bad=[r for r in val if r[1]==0 and r[2]<=0]
    assert not bad,bad
    if E:
        result=order(K,axes)
        if not result:result=order(K,axes,False,True)
        if not result:
            status('no order',w,E)
            return D,T,None
        axes=result[0]
    cost=[]
    for i,j in enumerate(axes):
        r=[split(k,j)for k in K if deg(k)[j]]
        cost.append(len(r))
        fl=flags(r,axes[i+1:])
        if i+1<len(axes):assert all(t==1 for gp in fl for _,t in gp),fl
        K=reduce1(K,j)
        assert K is not None
    if show:status('ratio stage',w,len(T),len(val),cost,prod(cost),axes)
    return D,T,axes
def main(c,n):
    A=restore(tile(c,n,3))
    V=defaultdict(int);profile=[]
    for w in (0,1):
        D,T,axes=test(A,w)
        if 'plan'in sys.argv:continue
        path=root/f'{c}_{n}_ratio{w}.json'
        if not path.exists():
            from v20rfpent65_push import fixed
            val,p=fixed(D,T,axes,str(path.with_suffix('')))
            save(path,[val,p])
        val,p=read(path)
        profile.append(p)
        for j,y in val.items():V[int(j)]+=s.sympify(y)
        del D,T;cacheclear();gc.collect()
    if 'plan'in sys.argv:return
    out={str(j):str(a)for j,t in V.items()if(a:=s.expand(t))}
    path=checkpt(c,n,3)
    if path.exists():
        old,_=read(path)
        assert all(s.expand(s.sympify(old.get(j,'0'))-s.sympify(out.get(j,'0')))==0 for j in set(out)|set(old)),(out,old)
        status('confirmed',c,n,out)
    else:save(path,[out,dict(ratio=profile)])
    return out
if __name__=='__main__':main(*map(int,sys.argv[1:3]))

