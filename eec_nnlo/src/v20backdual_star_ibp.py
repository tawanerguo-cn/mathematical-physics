"""IBP for the mixed z and zbar star. Keep the diagonal pole until after the pair reduction."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_star import *
from v20backgap12_recast import regroup,new
from v20rvjet_acomp import compress
from v20rvjet_ibp import addterm

ZERO=(0,)*6
R0=R(0);R1=R(1)
def dis(i,j,n=1):
    return (1 if i>j or not n%2 else -1,tuple(n*k for k in DISTS[ix(i,j)]))
def times_geo(x,y):return x[0]*y[0],tuple(a+b for a,b in zip(x[1],y[1]))
def add0(v,w,f=1,g=0,p=(1,ZERO)):
    sg,exp=p
    for (i,u),(a,c)in w.items():
        key=i,tuple(h+j for h,j in zip(exp,u))
        r,t=v.get(key,(R0,R0))
        v[key]=r+a*(f*sg),t+c*(f*sg)+a*(g*sg)
def den(w):
    out={};k=1/(1+b)
    add0(out,w,k,-k*k)
    return out
@cache
def f11(i,j):
    if i!=j:return {(ix(i,j),ZERO):(R0,R1)}
    return {(ix(i,l),ZERO):(-b,-R1)for l in range(4)if l!=i}
@cache
def f10(i):
    out={}
    for l in range(4):
        if l!=i:add0(out,f11(i,l),b/(1-2*b),0,dis(l,i))
    return out
@cache
def f20(i):
    r={}
    add0(r,f11(i,i),-b)
    for l in range(4):
        if l!=i:
            add0(r,f10(i),-b,-1,dis(i,l,-1))
            add0(r,f10(l),b,1,dis(i,l,-1))
    return den(r)
@cache
def f21(i,j):
    r={}
    if i!=j:
        z=dis(i,j,-1)
        add0(r,f11(i,i),-b,0,z)
        add0(r,f11(j,j),-b,0,z)
        add0(r,f11(i,j),2*b,0,z)
    for l in range(4):
        if l!=i:
            add0(r,f11(i,j),-b,-1,dis(i,l,-1))
            add0(r,f11(l,j),b,1,dis(i,l,-1))
    return den(r)
@cache
def f22(i,j):
    assert i!=j
    r={}
    add0(r,f11(i,i),-b,0,dis(i,j,-2))
    add0(r,f11(j,j),-b,0,dis(i,j,-2))
    add0(r,f11(i,j),2*b,0,dis(i,j,-2))
    add0(r,f21(j,i),2*b,0,dis(i,j,-1))
    add0(r,f21(j,j),-2*b,0,dis(i,j,-1))
    for l in range(4):
        if l!=i:
            add0(r,f21(j,i),-b,-1,dis(i,l,-1))
            add0(r,f21(j,l),b,1,dis(i,l,-1))
    return den(r)
def moment2(i,j,p,q):
    if p<q:i,j,p,q=j,i,q,p
    if p==q:return f11(i,j)if p==1 else f22(i,j)
    if not q:return f10(i)if p==1 else f20(i)
    return f21(i,j)
def cprod(n,i):
    z=(1,ZERO)
    for j,a in enumerate(n):
        if j!=i and a:z=times_geo(z,dis(i,j,-a))
    return z
def mono(n,i,k):
    # derivative order k of prod_{j != i} (z-z_j)^-n_j at z=z_i
    if not k:
        yield cprod(n,i)
        return
    for j,r in enumerate(n):
        if j!=i and r:yield times_geo(cprod(n,i),times_geo((-r,ZERO),dis(i,j,-1)))
@cache
def geom(n,h):
    N=2*h-2
    assert max(n)<=min(2,h-1) and min(n)>=0 and sum(n)>=N
    x=defaultdict(int)
    for i,a in enumerate(n):
        if not a:continue
        for p in range(1,a+1):
            if sum(n)==N:
                for sgn,y in mono(n,i,a-p):
                    x[i,0,p,0,y]+=2*sgn
            for j in range(i):
                for q in range(1,n[j]+1):
                    for k in range(a-p+1):
                        for l in range(n[j]-q+1):
                            pref=2*((-1)**l)*prod(range(N-k-l+1,N+1))
                            z=times_geo((pref,ZERO),dis(i,j,N-k-l))
                            for u in mono(n,i,a-p-k):
                                for v in mono(n,j,n[j]-q-l):
                                    sgn,y=times_geo(times_geo(z,u),v)
                                    x[i,j,p,q,y]+=sgn
    return [(i,j,p,q,(sgn,y))for (i,j,p,q,y),sgn in x.items()if sgn]
@cache
def pref(n,h,u):
    return (R(Q(-1,4)**(h-1))*poch(u,-2)*prod((poch(x,1)for x in n),start=R1)/
             (b*prod((Q(2*k+1,2)+b for k in range(h-1)),start=R1)))
@cache
def angular(n,h,u):
    pre=pref(n,h,u)
    assert pre.val()>=-3,(n,h,u,pre)
    Y={}
    for i,j,p,q,z in geom(n,h):
        add0(Y,moment2(i,j,p,q),p=z)
    pole={};f={}
    for (i,y),(r,t)in Y.items():
        if t:f[y,i,0]=shifted(t*pre)
        if r:pole[y,i,0]=shifted(r*pre)
    assert not any(t.length()for t in compress(pole,1).values()),(n,h,u,'delta')
    return compress(f,1)
def raw_star():
    fs=(0,1,14,15)
    rows=regroup(new(2))[fs]
    # The three columns factor by 1,-3/2,1/2 already on the tensor.
    check=defaultdict(P)
    for c,t,q in rows:check[c,t]+=q
    assert set(c for c,t in check)=={0,1,2}
    for c,t in list(check):
        assert check[c,t]==(1,Q(-3,2),Q(1,2))[c]*check[0,t]
    h=gauss.H(fs)
    z=defaultdict(P)
    for c,f,u,v,w,g in h.basis([row for row in rows if row[0]==0]):
        assert f==0
        d=u+v
        for m,q in g.terms():
            i,j,x,y,l,k=map(int,m)
            n=(x+y+l-2*u-v,d-l,d-y,d-x)
            a0=1+i+d-x-y+w[1];a1=1+j+d-y-l+w[3]
            p=a0+a1+w[5]
            s=(p-1,-p-w[4]-w[2]-w[6]-1,a1-1,a0-1,w[2],w[4])
            A=z[n,d,u,s];A[k]+=q
    return {k:p for k,p in z.items()if p}
def source5():
    z=raw_star();w={}
    for (n,h,u,q),p in z.items():
        f=Series(p.coeffs(),prec=6)
        for (g,j,c),y in angular(n,h,u).items():
            a=tuple(x+v for x,v in zip(g,q))
            addterm(w,(a,j,c),y*f)
    return compress(w,1)
def solve5():
    t=source5();st=time.monotonic()
    print('source',len(t),min(h.valuation()for h in t.values()),flush=True)
    total=defaultdict(Q)
    for a,c in PAIRS:
        K=Star(a,c)
        for (col,n,j),q in project(K,t,smooth(((-2,0,1),(1,0,3),(3,0,-1)))).items():
            assert col==0
            for i,w in enumerate((1,Q(-3,2),Q(1,2))):total[i,n,j]+=w*q/6
        print('processed',a,c,usage(),round(time.monotonic()-st,2),flush=True)
    return {k:q for k,q in total.items()if q}
if __name__=='__main__':
    t=solve5()
    print(formula(t),flush=True)
    write('s_2',T5,t)
