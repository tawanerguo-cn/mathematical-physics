"""One mixed three-leg propagator, mask 13 or 21, using a triangular system."""
from collections import defaultdict,Counter
from math import prod,comb
from functools import lru_cache
from v20rec_kernel import *
from v20rec_exact import Q

def reduce_inner(h):
    @lru_cache(None)
    def rf(i,n):
        return prod((i*h+j for j in range(n)),start=Q(1)) if n>=0 else 1/prod(i*h-j for j in range(1,1-n))
    @lru_cache(None)
    def avg(i,j,p,q):
        return rf(i,p)*rf(j,q)/rf(i+j,p+q)
    @lru_cache(None)
    def I(q):
        # E[d^q/D],  d=1-w, D=d+t*w*(1-u)
        if not q:return {(0,0,1):Q(1)}
        out=defaultdict(int)
        if q>0:
            d=(2*h+q-2)/(3*h+q-2)
            out[0,-1,0]=avg(2,1,0,q-1)
            for (a,b,r),x in I(q-1).items():out[a+1,b-1,r]-=x*d
        else:
            c=(3*h+q-1)/(2*h+q-1)
            out[-1,0,0]=c*avg(2,1,0,q)
            for (a,b,r),x in I(q+1).items():out[a-1,b+1,r]-=x*c
        return out
    @lru_cache(None)
    def both(p,q):
        # E[w^p d^q /D]
        if p==0:return I(q)
        if p<0 and not q:return {(0,0,1-p):Q(1)}
        result=defaultdict(int)
        if p>0:terms=[(1,p-1,q),(-1,p-1,q+1)]
        elif q>0:terms=[(1,p,q-1),(-1,p+1,q-1)]
        else:terms=[(1,p+1,q),(1,p,q+1)]
        for s,i,j in terms:
            for k,v in both(i,j).items():result[k]+=s*v
        return result
    @lru_cache(None)
    def atom(i,j,k):
        # E[w^i d^j u^k /D], normalized by its no-D counterpart
        result=defaultdict(int)
        norm=avg(2,1,i,j)*avg(1,1,k,0)
        for l in range(k+1):
            f=comb(k,l)*(-1)**l/norm
            for r in range(l):
                result[-1-r,0,0]+=f*(-1)**r*avg(2,1,i-1-r,j+r)*avg(1,1,l-1-r,0)
            for (a,b,t),x in both(i-l,j+l).items():result[a-l,b,t]+=f*(-1)**l*x
        return result
    return atom

def basis(h,P,N,series=False):
    # Y=(1,G,H_1,...,H_P), G=E[1/D], H_j=E[w^-j/D]
    A=Mat(P+2,P+2);B0=Mat(P+2,P+2);v=Mat(P+2,1)
    A[1,0]=1-3*h;A[1,1]=h-1
    B0[1,0]=3*h-1;B0[1,1]=1-2*h
    for j in range(1,P+1):
        A[j+1,j]=3*h-1-j; A[j+1,j+1]=j-2*h
    v[0,0]=1
    w1=(3*h-1)/(h-1)
    w2=(3*h-1)*(2*h-1).gamma()*(1-h).gamma()*h.rgamma()*half**(h-1)
    left0=[];left1=[]
    for n in range(N+32):
        u,w=w1,w2
        col0=[C(int(n==0))];col1=[C(0)]
        for j in range(P+1):
            v[j+1,0]+=u+w
            col0.append(u);col1.append(w)
            u*= (3*h-2-j)/(2*h+n-1-j)
            w*= (3*h-2-j)/(3*h+n-2-j)
        w1*=half*(h+n)/(2-h+n)
        w2*=half*(2*h-1+n)/(n+1)
        left0.append(col0);left1.append(col1)
    Y=Sys(A,B0,v.mid())
    if not series:return Y
    M=N+32
    right=[[C(0)]*(P+2) for n in range(M)]
    right[0][0]=C(1);right[0][1]=(3*h-1)/(2*h-1)
    for n in range(M-1):right[n+1][1]=right[n][1]*half*(n+h)/(n+2*h)
    for j in range(1,P+1):
        hom=[C(1)]
        for n in range(M-1):
            s=(n+2*h-j)*half/(n+1)
            hom.append(hom[-1]*s)
            right[n+1][j+1]=s*right[n][j+1]-half*(3*h-1-j)*right[n][j]/(n+1)
        corr=(v[j+1,0]-sum(u[j+1]for u in right))/sum(hom)
        for n in range(M):right[n][j+1]+=hom[n]*corr
    return Y,(left0,left1,right)

def series_moment(a,b,L):
    # L[n] includes the factor 2^(-n) and the Frobenius exponent evaluated at 1/2.
    m=C(0);v=[C(0)]*len(L[0])
    halfab=half**(a+b)
    for n in reversed(range(len(L))):
        m=((a+b+n)*m/2+halfab)/(a+n)
        for i,x in enumerate(L[n]):v[i]+=m*x
    return Mat([[x]for x in v])

def mu0(h,a,b,L):
    return (series_moment(a,b,L[0])+half**(1-h)*series_moment(a+h-1,b,L[1])+series_moment(b,a,L[2])).mid()

def first_cauchy(S,a,b,mu,N):
    # For k=1 the hypergeometric equation has a first integral.
    I=eye(S.A.nrows())
    D=S.A+I*a;E=D+S.B+I*b
    u=mu;val=mu;mom=[mu]
    for n in range(N+26):
        u=(E+I*n).solve(D*u+u*n).mid()
        val+=u*half**(n+1)
        if n<20:mom.append(u)
    Z=Mat(1,I.nrows())
    G=(E-I)*mu
    A=blocks(I-E,G,Z,Mat([[0]]))
    R=blocks(E-I-D,-G,Z,Mat([[0]]))
    return Sys(A,R,stack(val,Mat([[1]]))),mom

def exterior(h,U,mu,N,pts,n0=-9,n1=1,ns=8):
    # Same X moments for all families after subtracting the simple t pole.
    a=4*h+1+n0;b=2*h+1+n1; k=4*h
    I=eye(U.A.nrows());D=U.A+I*a;E=D+U.B+I*b
    init=stack(mu,Mat([[1]]))
    m=analytic_left(U,a,b,N+32,init)+U.flip().left(b,a,N+32)
    allM=[m]
    for n in range(N+22+ns):
        m=(E+I*n).solve(D*m+m*n).mid()
        allM.append(m)
    out={}
    for lag in range(ns):
        zero=I*0
        u=C(1);y=0*init;dy=0*init
        for n in range(N+20):
            val=allM[n+lag]*u
            y+=val;dy+=val*n
            u*=(k+n)/(2*(n+1))
        V=Sys(blocks(zero,I,zero,I*(1-lag)-E),blocks(zero,zero,-(D+I*lag)*k,U.B+I*(b-1-k)),stack(y,dy).mid())
        assert V.v[0,0].is_finite()
        vals=V.values([z for z in pts if z!='C_parameter'],N,True)
        for d,p in [(-3,1),(-3,2),(-2,0),(-2,1)]:
            q=2*h+d
            v={z:w*(C(z)**p*(1-C(z))**q*(C(z)*(1-C(z)))**(h-1))for z,w in vals.items()}
            if 'C_parameter' in pts:v['C_parameter']=integral(V,h+1+p,h+1+q,N+32)*6
            out[lag,d,p]=v
    return out

def triple_raw(b,T,N,pts=angles,extra=None):
    h=1+b
    if extra is None:
        H,P,r,s=compressed(T,b)
    else:
        H,P,r,s=compressed(T,b,red=extra[0])
    a=2*h+1+r;d=2*h+s
    if extra is None:
        W,L=basis(h,P,N,True)
        mu=mu0(h,a,d,L)
    else:
        # A removable resonance in a homogeneous solution of the v transform.
        a+=half**(N//2)
        W,mu=extra[1](a,d)
    U,mom=first_cauchy(W,a,d,mu,N)
    kk=[k for k in H if k[4]<0]
    n0=min(k[0]for k in kk);n1=min(k[1]for k in kk)
    ns=1+max(k[0]+k[1]-n0-n1 for k in kk)
    vals=exterior(h,U,mu,N,pts,n0,n1,ns)
    cols=defaultdict(lambda:defaultdict(lambda:C(0)))
    weights=defaultdict(lambda:defaultdict(int))
    norm=normalization(h)
    for (F,J,D,p,l,ix,k0),coef in H.items():
        if l<0:
            for k in range(J-n1+1):
                v=vals[F-n0+k,D,p];mul=comb(J-n1,k)*(-1)**k
                for z,V in v.items():
                    w=V[ix,0]*mul
                    for c,x in coef.items():cols[z][c]+=w*x
        else:
            for c,x in coef.items():weights[F,J,D,p,k0][c]+=x*mom[l][ix,0]
    for (F,J,D,p,k0),coef in weights.items():
        a0=4*h+1+F;b0=2*h+1+J;q=2*h+D
        Y=gauss(a0,4*h+k0,a0+b0)
        fact=B(a0,b0)
        for z,v in evaluate(h,Y,p,q,N,pts).items():
            for c,x in coef.items():cols[z][c]+=v*x*fact
    out={z:{c:x*norm for c,x in L.items()}for z,L in cols.items()}
    assert all(x.is_finite()for L in out.values()for x in L.values())
    return out

def collect(T,b,red=None):
    reduce=red or reduce_inner(1+b)
    out=defaultdict(lambda:defaultdict(int))
    for (g,a,d,m,cy,cx,atom),coeff in numeric(T,b).items():
        assert atom
        for n in range(d+1):
            L=g+a+n;J=g+d;R=m; F=L+R+cy;D=R+cy+a
            p=g+n
            f=comb(d,n)*(-1)**n
            for (dt,ds,ix),v in reduce(*atom).items():
                k=F,J,D,p,L+dt,R+ds,cx,ix
                for c,x in coeff.items():out[k][c]+=x*(f*v)
    return {k:{c:v for c,v in L.items() if v} for k,L in out.items() if any(L.values())}

def compressed(T,b,show=False,red=None):
    # Split t shifts against the unshifted 1/(1-X*t) kernel.
    data=collect(T,b,red)
    imin=min(k[4] for k in data);jmin=min(k[5] for k in data)
    P=max(k[7]for k in data)-1
    out=defaultdict(lambda:defaultdict(int))
    for (F,J,D,p,i,j,cx,ix),L in data.items():
        r=i-imin;s=j-jmin
        def add(f,k):
            for c,v in L.items():out[k][c]+=v*f
        if not cx:
            for a in range(s+1):
                add((-1)**a*comb(s,a),(F,J,D,p,r+a,ix,-1))
            continue
        assert cx==-1
        add((-1)**s,(F-r-s,J+s,D,p,-1,ix,0))
        for a in range(s+1):
            for l in range(r+a):
                add(-(-1)**a*comb(s,a),(F+l-r-a,J,D,p,l,ix,0))
    H={k:{c:v for c,v in L.items()if v}for k,L in out.items() if any(L.values())}
    if show:
        print('input',len(data),'output',len(H),'P',P,'min',imin,jmin)
        print('constant',len({k[:4]for k in H if k[4]>=0}))
        print('cauchy',len({k[:4]for k in H if k[4]<0}),sorted({k[:4]for k in H if k[4]<0}))
        print('master sets',sorted({(k[0],k[1],k[1]+k[2]) for k in H if k[4]<0}))
    return H,P,imin,jmin

if __name__=='__main__':
    ctx.prec=256
    T=load('mixed13')
    from time import perf_counter
    for N in [50,90]:
        start=perf_counter()
        X=triple_raw(C('.024'),T,N)
        print(N,perf_counter()-start,sum(X['0.5'].values()).str(24),sum(X['C_parameter'].values()).str(24),flush=True)
