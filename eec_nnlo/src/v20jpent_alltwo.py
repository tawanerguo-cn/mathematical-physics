"""Arbitrary integer shifts of the spherical average needed for pinch 2."""
from v20jpent_allzero import *
from v20rvjet_acond import gamma_series
def slopes0(j):return ((0,3,3),(3,0,-3),(-3,0,3))[j]
def res0(j):
    a,p,q=slopes0(j)
    A=s.Matrix([[0,a,0,0],[0,-1,0,0],[-1-a,2*(1+a),1+a+p,0],[-1,0,0,1+a+p]])
    B=s.Matrix([[a,-a,-a,0],[0,1+a,-q,0],[1+a,-2*(1+a),q-1-a,0],[1,0,0,-1-p]])
    return (A,B)if p==0 else (A[:3,:3],B[:3,:3])
@lru_cache(None)
def spin_start(j):
    a,p,q=slopes0(j)
    y=regular_gamma((1+p+a,1+q),(2+p+q+a,))
    h=gamma_series(((0,1+p+a),(1,1+q)),((1,2+p+q+a),))
    def iv(l,t):
        return gamma_series(((1,1),(1+l,1+p),(1+t,1+a),(-l-t-1,-1-a-p)),
            ((-l,-p),(-t,-a),(2+l+t,2+a+p)))
    v=iv(0,-1);z=iv(-1,0)
    return [s.Matrix([y[k],0,(1+a)*(h[k]+v[k])]+([h[k]+z[k]]if not p else []))for k in range(N+1)]
def a0(j):return tuple(k*b for k in slopes0(j))
def one(x):return shift(x,U)
def invu(x):return shift(x,times(U,-1))
def bar(x):return mix(x,shift(x,U,-1))
def invb(x):return shift(x,times(V,-1))
def mul(x,k):return shift(x,c=k)
def d(j,X):
    A,B=res0(j)
    T={}
    for (dt,i),v in X.items():
        put(T,(dt,i),v*dt[2]);put(T,(add(dt,U),i),-v*(dt[2]+dt[3]))
        for k in range(A.rows):
            put(T,(dt,k),v*R(A[i,k])*b)
            put(T,(add(dt,U),k),-v*R(A[i,k]+B[i,k])*b)
    return {k:v for k,v in T.items() if v}
@lru_cache(None)
def Y(j,n,l=0,k=0):
    a,p,q=a0(j);a+=n
    X=lambda h,i=0,m=0:Y(j,h,i,m)
    K=1+a+2*b+p+q
    if l>0:
        x=X(n,l-1,k)
        return mul(mix(mul(x,a+b+p+l),mul(one(x),-a),mul(d(j,x),-1)),1/(K+l+k))
    if k>0:return mix(X(n,l,k-1),mul(X(n,l+1,k-1),-1))
    if l<0 and k<0:return mix(X(n,l+1,k),X(n,l,k+1))
    if l<0 or k<0:
        if l==-1 and not p:
            if not n:return mul(base(3),1/b)
            if n>0:
                return mul(mix(mul(one(X(n-1,-1)),a),mul(X(n),2*K),mul(X(n-1),-a)),1/(a+2*b))
            return mul(invu(mix(mul(X(n+1,-1),a+1+2*b),mul(X(n+1),-2*(K+1)),mul(X(n),a+1))),1/(a+1))
        pp=q+k+1 if k<0 else p+l+1
        i,m=(0,k+1)if k<0 else (l+1,0)
        yy=X(n,i,m)
        R0=one if k<0 else bar
        v=mix(mul(yy,pp),mul(R0(yy),-a),mul(d(j,yy),-1 if k<0 else 1))
        z=mul(v,K+i+m)
        if a:z=mix(z,mul(R0(X(n-1,i,m)),a*(a+b)))
        return mul(z,1/(pp*(pp+b)))
    if n==0:return mul(base(0),1/K)
    if n==-1:return mul(base(2),1/(a+1+b))
    if n<0:
        c=a+1;z=X(n+1);w=d(j,z)
        u=invb(invu(mix(d(j,w),mul(mix(w,mul(one(w),-2)),b))))
        return mul(mix(u,mul(z,c*(c+1+2*b))),1/(c*(c+b)))
    z=X(n-1);w=X(n-1,1)
    t=mix(w,mul(one(z),-1))
    h=mix(d(j,w),mul(one(d(j,z)),-1),mul(one(bar(z)),2*a-1+2*b))
    return mix(t,mul(one(t),-2),mul(h,2/(a+2*b)))
@lru_cache(None)
def ang2(det,p,q,r,y,g):
    # Z^a W^p (1-W)^q. For j=0,2 choose Z=p, W=r, for j=1 interchange.
    if det==1:n,h,i,l=r,y,p,q
    else:n,h,i,l=p,q,r,y
    if h<0:raise ValueError((det,p,q,r,y,g))
    a=slopes0(det)[0]*b
    def atom(t):
        if not g:return Y(det,t,i,l)
        X=Y(det,t,i-1,l-1)
        S=mix(one(Y(det,t-1,i-1,l-1)),Y(det,t-1,i,l-1),mul(one(Y(det,t-1,i,l-1)),-2))
        return mul(mix(mul(X,2*b+a+t),mul(S,-a-t)),-1/(4*(2*b-1)))
    return mix(*(mul(atom(n+j),sign(j)*comb(h,j))for j in range(h+1)))
@lru_cache(None)
def rational2(n,A,k):
    if A<=1:return rational(n,A,k)[1]
    if not k:return lam_scalar(A,n+1,1)
    return mix(shift(rational2(n,A,k-1),PT),shift(rational2(n,A-1,k),PR,-1))
@lru_cache(None)
def two_eik(nu,eta,A):
    n,l,j=nu
    i=2+n+l-A-(1+eta)
    h=1+j-A
    r,G=gamma(((A,-1),(i,1),(h,1)),((i+h,2),))
    L=mix(*(mul(rational2(l+k,A,1+eta),sign(k)*comb(n,k))for k in range(n+1)))
    return r,G,L
@lru_cache(None)
def provider2(j):
    P,Q=res0(j)
    h=P.rows;n=3*h;I=s.eye(n)
    L=[X.extract([0,1,5],[0,1,5])for X in xp(True)]
    E=[kron(M,s.eye(h))for M in L]
    E[0]+=2*I;E[1]+=5*I;E[2]+=I+kron(s.eye(3),P)
    E[3]+=I*(1+3*int(j!=0))+kron(s.eye(3),Q)
    E[4]-=8*I
    U=tuple(E[2:]);T=push(U,(s.diag(E[0],E[0]),s.diag(E[1],E[1])))
    ini=[kron(s.Matrix([1,1,0]),x)for x in spin_start(j)]
    return U,T,ini
def src2(c,E,det):
    if c!='FAf':yield from FF.fullterms(c,E,2,det);return
    for pw,nu,eta,u in terms(E,2,det):
        A=1+pw[-1]-eta
        if pw[-1]:
            yield pw[:7]+(0,0,1),(1,0,0),0,A,u
            yield (pw[0],pw[1],pw[2]+1,*pw[3:7],0,0,1),(0,1,0),0,A,u
        else:yield pw[:7]+(0,0,0),nu,eta,A,u
def term2(c,E,j):
    dest={};k,H=norm()
    for pw,nu,eta,A,val in src2(c,E,j):
        p,q,f,x,y,r,v,M,Z,g=pw
        assert M==Z==0
        h,G,L=two_eik(nu,eta,A)
        base=basepow(j,(p,q,f,x,y,r,v,g))
        a=ang2(j,p,q,r+int(j!=2),y+int(j!=1),g)
        pref=k*h*val;GG=combine(G,H)
        D=4 if j else 3
        for (w,z),u in L.items():
            i=(0,1,5).index(z)
            for (ds,l),d0 in a.items():
                put(dest,(add(base,add(w,ds)),i*D+l,GG),pref*u*d0)
    return {k:v for k,v in dest.items()if v}
def second_check():
    for E in [7,14]:
        v={(j,):term2('FAf',E,j)for j in range(3)}
        out=newfinish(v,provider2)
        write(E,'cut2gen',out)
if __name__=='__main__':second_check()

def integrate2(c,E,j,eu,K):
    table=term2(c,E,j)
    reduced=eu.process(table)
    out=defaultdict(lambda:s.S.Zero)
    for (a,g),v in reduced.items():
        w=v.series(3)
        if not w:continue
        assert min(w)>=3-N
        for m in range(0,4-min(w)):
            t=sum(reg(g)[i]*K[m-i][a]for i in range(m+1))
            for n,h in w.items():
                if n+m<=3:out[n+m-2]+=t*h
    return {j:s.expand(v)for j,v in out.items()}
def run2(L):
    solvers=[]
    for j in range(3):
        U,T,ini=provider2(j)
        e=Extended(U,T);K=moments(*T,moments(U[0],U[1],ini))
        solvers.append((e,K))
    for c,E in L:
        tag=c+'_'+'_'.join(map(str,E))
        if (results/('v20jpent_'+tag+'_cut2all.json')).exists():continue
        t=time.time()
        a=merge(*(integrate2(c,E,j,*solver)for j,solver in enumerate(solvers)))
        write(tag,'cut2all',a)
        print('elapsed',time.time()-t,flush=True)

