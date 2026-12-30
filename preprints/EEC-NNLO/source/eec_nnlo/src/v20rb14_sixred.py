"""Exact reduction at the pole 1-y+Ly g. The two adjacent powers of y are kept last."""
from v20rb14_six import *

def lower6(T,verbose=False):
    st=time.monotonic()
    tag,off,j0,raw=prepare_raw(T,table6)
    k0=min(0,min(k-n+1 for k,p,n,a,b,d,j in raw))
    k1=max(0,max(k+j-1 for k,p,n,a,b,d,j in raw))
    Kden=H(2,k0+1,k1-k0)
    Y=defaultdict(zero);V=defaultdict(zero);B=defaultdict(zero)
    jm=max(q[-1]for q in raw)
    j0-=jm-1
    for q,u in raw.items():
        k,p,n,a,b,d,j=q
        if j>0:
            Y[q]+=u*H(2,k0+1,k-k0)
        else:
            for m in range(1-j):
                for r in range(1-j-m):
                    v=u*Kden*l**(m+jm-1)*comb(-j,m)*comb(-j-m,r)*(-1)**r
                    V[k,p-m,n,a,b,d+m+r]+=v
    # D^-j: tangency of y d_y-t d_t to f shifts K and creates the y=1 face.
    for j in range(jm,1,-1):
        for q in list(Y):
            if q[-1]!=j:continue
            k,p,n,a,b,d,_=q
            u=Y.pop(q)*Q(1,j-1)
            Y[k+1,p,n,a,b,d,j-1]-=u*(3*h+d-n-j+1)
            Y[k+1,p+1,n+1,a,b,d,j-1]-=u*(eta+p)
            B[k+1,p+j-1,n,a,b]+=u*H(2,k+1,k1-k)*l**(jm-j)
    Y=clean(Y)
    n1=max(q[2]for q in Y)
    j0-=n1-1
    R=defaultdict(zero)
    for q,u in Y.items():R[q[:-1]]+=u*l**(n1-q[2]+jm-1)
    for n in range(n1,1,-1):
        for q in list(R):
            if q[2]!=n:continue
            k,p,_,a,b,d=q
            v=R.pop(q)
            R[k-1,p,n-1,a,b,d-1]+=v
            R[k,p,n-1,a,b,d-1]-=v
    R=clean(R)
    pm=min(q[1]for q in R);p1=max(q[1]for q in R)
    j0-=p1-pm
    R=defaultdict(zero,{q:v*l**(q[1]-pm)for q,v in R.items()})
    V=defaultdict(zero,{q:v*l**(n1-1+p1-pm)for q,v in V.items()})
    B=defaultdict(zero,{q:v*l**(n1-1+p1-pm)for q,v in B.items()})
    for p in range(pm,p1):
        for q in list(R):
            if q[1]!=p:continue
            k,_,n,a,b,d=q
            v=R.pop(q)
            R[k,p+1,n,a,b,d]+=v
            R[k,p+1,n,a,b,d-1]-=v
            V[k,p+1,n,a,b,d-1]+=v*H(2,k+1,k1-k)*l**(p1-p-1)
    R=clean(R)
    km=min(q[0]for q in R);kt=max(q[0]for q in R)
    assert km>=k0 and kt<=k1
    off-=kt-km
    R=defaultdict(zero,{q:v*xx**(kt-q[0])for q,v in R.items()})
    V=defaultdict(zero,{q:v*xx**(kt-km)for q,v in V.items()})
    B=defaultdict(zero,{q:v*xx**(kt-km)for q,v in B.items()})
    for k in range(kt,km,-1):
        for q in list(R):
            if q[0]!=k:continue
            _,p,n,a,b,d=q
            v=R.pop(q)
            R[k-1,p,n,a+1,b,d-1]+=v
            R[k-1,p,n,a,b+1,d]+=v*xx
            V[k,p,n,a+1,b,d-1]-=v*H(2,k+1,k1-k)*xx**(k-km-1)
    R=clean(R)
    if verbose:print('pole',len(R),len(V),len(B),time.monotonic()-st,flush=True)
    b0=min(q[4]for q in R)
    S=max(q[3]+q[4]for q in R)
    a0=S-b0
    T=defaultdict(zero)
    for (k,p,n,a,b,d),u in R.items():
        for j in range(S-a-b+1):T[b-b0+j,d]+=u*comb(S-a-b,j)
    T=clean(T)
    im=max(i for i,d in T)
    A=h+a0;Q0=h+b0;K=eta+km;P=eta+p1
    def rp(i,m):return H(1,a0-m+1,m-i)*xx**(m-i)
    T=defaultdict(zero,{q:v*rp(max(1,q[0]),im)for q,v in T.items()})
    off-=im-1
    V=defaultdict(zero,{q:v*rp(1,im)for q,v in V.items()})
    B=defaultdict(zero,{q:v*rp(1,im)for q,v in B.items()})
    for i in range(im-1,0,-1):
        for q in list(T):
            if q[0]!=i+1:continue
            d=q[1];v=T.pop(q)
            T[i,d-1]-=v*(A+K-i)
            T[i,d]+=v*xx*(Q0+i+K-1)
            T[i-1,d-1]+=v*(Q0+i-1)*rp(max(1,i-1),i)
            V[km+1,p1,1,a0-i,b0+i,d-1]+=v*rp(1,i)*H(2,km+1,k1-km)
    T=clean(T)
    if verbose:print('w',len(T),len(V),len(B),im,time.monotonic()-st,flush=True)
    d0=min(d for i,d in T)
    d1=max(d for i,d in T)-1
    aa=p1-km-1;bb=p1+a0-1
    def dp(d,l):return H(3,aa+d,l-d)*H(6,bb+d,l-d)
    # M+(d+P-1)I has diagonal d+P-1-K, d+P-2+A.
    T=defaultdict(zero,{q:v*dp(d0,min(q[1],d1))for q,v in T.items()})
    V=defaultdict(zero,{q:v*dp(d0,d1)for q,v in V.items()})
    B=defaultdict(zero,{q:v*dp(d0,d1)for q,v in B.items()})
    for d in range(d0,d1):
        t=3*h+d
        z0=t+P-1-K;z1=t+P-2+A
        u0=T.pop((0,d),zero());u1=T.pop((1,d),zero())
        w0=u0*z1+u1*Q0;w1=u1*z0
        # U_d = (M+(d+P-1)I)^-1 [x N_(d+1) U_(d+2)-Q U_(d+1)-inhom.]
        s=1-P-l*t+(P-1)*l-xx*(t+1)
        T[0,d+1]-=w0*(xx*(Q0+K-t)+K+s)+w1*Q0
        T[1,d+1]-=w1*(xx*(1-t)-A+1+s)-w0*xx*A
        f=one if d+1==d1 else dp(d+1,d+2)
        # The d+2 column carries the remaining reciprocal z0*z1 at d+1.
        T[0,d+2]+=w0*xx*(Q0+K-t-1)*f
        T[1,d+2]-=(w0*A+w1*t)*xx*f
        kfac=dp(d+1,d1)*H(2,km+1,k1-km)
        V[km+1,p1,1,a0,b0,d+1]+=w0*kfac
        V[km+1,p1,1,a0,b0,d]-=2*w0*kfac
        V[km+1,p1,1,a0-1,b0+1,d]-=w1*kfac
        V[km,p1,1,a0,b0,d]+=w0*kfac*(K+P-1)
        V[km,p1,1,a0-1,b0+1,d]+=w1*kfac*(K+P-1)
    W={(i+2*(d-d1),):u*H(2,1,k1)for (i,d),u in T.items()if u}
    meta=k0,k1,a0,im,(aa,bb,d0,d1),off,j0
    key=km,p1,1,a0,b0,d1
    if verbose:print('d',len(V),len(B),key,meta,time.monotonic()-st,flush=True)
    return tag,key,meta,clean(V),clean(B),W

def scale6(h,meta):
    k0,k1,a0,im,(aa,bb,d0,d1),off,j0=meta
    return 1/(mult(2*h+1+k0,k1-k0)*mult(h+a0-im+1,im-1)*mult(3*h+aa+d0,d1-d0)*mult(6*h+bb+d0,d1-d0))

def compile6(T,verbose=True):
    ctx.prec=max(ctx.prec,870)
    tag,pk,meta,V,B,W=tab=lower6(T,verbose)
    spec,pref,F,B0=reg=regular(tab,verbose)
    q,R=line(reg,B,verbose)
    return tag,pk,meta,spec,pref,q,encoded(W),encoded(F),encoded(R)

def transfer6(h,T,N,angles=('0.5',),shift=None):
    ctx.prec=max(870,ctx.prec);h=h.mid()
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for base,G,offset in results9(h,T,N,(scale6,basis6)):
        vals=outer_fast(base,G,offset,h,N,angles,shift or '1e-24',reg='1e-17' if N<218 else '1e-21')
        for k,r in vals.items():
            for j,v in r.items():out[k][j]+=v
    return out

if __name__=='__main__':
    import sys
    if 'run' in sys.argv:
        from v20rb9_run import run
        run(data_extra((384,)),compile6,transfer6,'384',configs=((14,'.018',196),(20,'.012',244)),
            checks=((196,'1e-11'),(244,'1e-16')),prefix='v20rb14')
        raise SystemExit
    st=time.monotonic()
    T=data_extra((384,))
    tab=compile6(T)
    ctx.prec=870
    hb=C('1.043')
    print('compiled',time.monotonic()-st,flush=True)
    ref=evaluate(collect(T),hb-1,140)
    for N,shift in [(196,'1e-11'),(244,'1e-16')]:
        V=transfer6(hb,tab,N,('0.5','M1'),shift)
        for k,r in V.items():print(k,r['0.5'].str(16),(r['M1']/ref[k][1]-1).str(9))
        print(time.monotonic()-st,flush=True)

