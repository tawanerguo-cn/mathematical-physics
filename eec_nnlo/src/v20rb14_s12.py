"""Mass 12 and 13. The extra integration is over 1<=Omega<=1/y."""
from v20rb14_polar import *
from math import prod
from v20rb7_48sys import inner48
from v20rb7_equal import w_integral
from v20rb7_48red import reduce48,monomial
from v20rb7_horner import fast_shift

@cache
def shell12(i,powers):
    R=Ring.get(tuple('adyzJwWULqO'))
    a,d,y,z,J,w,W,U,L0,q,O=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    K=(w*a+W*d)*(L0+w*U)+(w*y+W*z)*(A-x)+x*w*W*J*((U+a-d)*(U+y-z)-U*U)
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,-1,v*q),
             (1,1,1,0,0,-u*((A-q)*(B-q)+sgn*v*q*J*((U+a-d)*(B-q)+(U+y-z)*(A-q))))]
    def cut(P):return R.from_dict({k:v for k,v in P.terms()if all(i<=j for i,j in zip(k,powers))})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(sum(powers)+1):
            if not p:break
            for m,v in p.terms():
                if tuple(m[:4])!=powers:continue
                c,pw,pW,pU,pL,pq,b=map(int,m[4:])
                f=v*(-1)**(n+sum(powers))*prod(factorial(k)for k in powers)/factorial(n)
                out.append((j+n,al,ext,inv,hp,pw,pW,pU,pL,pq,c,b,f))
            p=cut(p*K)
    return out

def table12(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        for col,n0,mm,p0,d0 in tr:
            m=list(map(int,mm))
            wt=Q(p0,d0)
            if m[7]>0:
                m[7]-=1
                for (sig,t,u),v in terms14(tuple(i for i in e if i!=12),tuple(m)):
                    out[(2,*sig),t,u][idx,colors[col],n0]+=wt*v
                continue
            f=e.count(3)-m[0]
            powers=m[1],m[2],m[4],m[5]
            assert f+2==sum(powers)
            k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
            for j,al,s,inv,hp,pw,pW,pU,pL,pq,c,i,fac in shell12(k,powers):
                p=j-f;n=pU+1;a=pw-n;b=pW
                z=(-f,pL+n-p,pq,al,s,inv)
                if hp<0:
                    sig=2,p,p,n,a,b,p+c-i
                    out[sig,z,(0,0,0)][idx,colors[col],n0]+=wt*fac
                else:
                    for l in range(1,i+2):
                        v=wt*fac*Q(factorial(i),factorial(i-l+1))
                        for mode,sgn in enumerate((1,-1)):
                            sig=mode,p-l,n,a,b,c-1-mode*(i-l+1),l
                            out[sig,z,(hp,0,0)][idx,colors[col],n0]+=v*sgn
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}

def source12(T,verbose=False,rows=None):
    st=time.monotonic()
    tag,off,j0,raw=prepare_raw(T,table12)if rows is None else rows
    V=defaultdict(zero);G=defaultdict(zero);Y=defaultdict(zero);Z=defaultdict(zero)
    for q,v in raw.items():
        if q[0]==2:V[q[1:]]+=v
        elif q[0]==3:G[q[1:]]+=v
        else:Y[q]+=v
    if verbose:print('raw',len(V),len(Y),time.monotonic()-st,flush=True)
    def regular(mode,p,n,a,b,d,v):
        if mode:V[p,p,n,a,b,d+1+p]+=v
        else:
            assert b>d,(p,n,a,b,d)
            for i in range(b-d):
                sig=p,n,a+i,d
                G[sig]+=v*((-1)**i*comb(b-d-1,i))
    # t derivative lowers every spurious (1+t) denominator to the first power.
    for j in range(max(q[-1]for q in Y),1,-1):
        for q in list(Y):
            if q[-1]!=j:continue
            m,p,n,a,b,d,_=q
            v=Y.pop(q)*Q(1,j-1)
            if n>1:Y[m,p,n-1,a,b,d,j-1]+=v*(n-1)
            else:Z[p,a,b,d,m]+=v
            Y[m,p+1,n,a,b,d-m,j-1]-=v
            Y[m,p+1,n,a,b,d,j-1]-=v*l
            Y[m,p+1,n+1,a,b,d,j-1]-=v*(2*l)
            Y[m,p+1,n,a-1,b+1,d,j-1]-=v*xx
            Y[m,p+1,n+1,a-1,b+1,d+1,j-1]-=v*(2*xx*l)
    Y=clean(Y)
    R=defaultdict(zero)
    for (m,p,n,a,b,d,j),v in Y.items():
        assert j==1
        for i in range(n-1):regular(m,p,n-1-i,a,b,d,v*(-1)**i)
        R[m,p,a,b,d]+=v*(-1)**(n-1)
    R=clean(R)
    p0=min(q[1]for q in R);pm=max(q[1]for q in R)
    def pp(p,m):return H(2,p+1,m-p)
    den=pp(p0,pm)
    V=defaultdict(zero,{q:v*den for q,v in V.items()})
    G=defaultdict(zero,{q:v*den for q,v in G.items()})
    Z=defaultdict(zero,{q:v*den for q,v in Z.items()})
    R=defaultdict(zero,{q:v*pp(p0,q[1])for q,v in R.items()})
    # Residue at t=-1 depends on K only through -xr(1-Ly).
    for p in range(p0,pm):
        for q in list(R):
            if q[1]!=p:continue
            m,p,a,b,d=q
            v=R.pop(q)
            R[m,p+1,a-1,b+1,d]-=v*xx
            R[m,p+1,a-1,b+1,d+1]+=v*xx*l
            v=v*pp(p+1,pm)
            regular(m,p+1,1,a,b,d-m,v)
            regular(m,p+1,2,a,b,d,v*l)
            regular(m,p+1,1,a-1,b+1,d,v*xx)
            regular(m,p+1,1,a-1,b+1,d+1,-v*xx*l)
            regular(m,p+1,2,a-1,b+1,d+1,v*xx*l)
    R=clean(R)
    if verbose:print('p',pm,len(R),len(G),len(V),len(Z),[(min(o),max(o))for o in zip(*R)],flush=True)
    S=max(q[2]+q[3]for q in R);b0=min(q[3]for q in R)
    U=defaultdict(zero)
    for (m,p,a,b,d),v in R.items():
        for i in range(S-a-b+1):
            U[m,b+i,d]+=v*comb(S-a-b,i)
    U=clean(U)
    assert all(U.get((1-m,b,d),zero())==-v for (m,b,d),v in U.items())
    if verbose:print('pole',len(U),len(G),len(V),len(Z),[(min(o),max(o))for o in zip(*U)],flush=True)
    # V,G,Z each carry the common denominator. The unsplit difference
    # still has (eta)_{p0}, and needs that same denominator before reduction.
    return (tag,off,j0,p0,pm,S,b0),clean(G),clean(V),clean(Z),{(b,d):v*den for (m,b,d),v in U.items()if not m}

if __name__=='__main__':
    import sys
    T=data_extra(tuple(map(int,sys.argv[1:]))or(585,))
    tab,G,V,Z,Y=source12(T,True)
    for term in (G,V,Z,Y):print(len(term),[(min(o),max(o)) for o in zip(*term)],flush=True)
    print(tab)

