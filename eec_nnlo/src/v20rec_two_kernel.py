"""Mixed 5,13/21 with nontrivial two-centre angular denominators."""
from v20rec_triple import *
from v20rec_kernel import analytic_left

def basis_v(h,N):
    # As functions of r=1-v. J = E[a^-2 / (1-a*r)].
    mass=(3*h-1)*(3*h-2)/((2*h-1)*(2*h-2))
    A=Mat(4,4);B0=Mat(4,4);u=Mat(4,1)
    c=3*h-2;d=2*h-2
    A[1,0]=(c-1)*mass;A[1,1]=1-c
    B0[1,0]=(1-c)*mass;B0[1,1]=h-1
    A[2,1]=1-h;A[2,2]=h-2
    B0[2,1]=h-1;B0[2,2]=1-h
    A[3,1]=h-1;A[3,3]=1-h
    B0[3,1]=1-h;B0[3,3]=h-2
    u[0,0]=1
    g=mass;f=C(0);w=C(0)
    for n in range(N+40):
        f=(half*n*f+(1-h)*g)/(n+2-h)
        w=(half*n*w+(h-1)*g)/(n+h-1)
        u[1,0]+=g;u[2,0]+=f;u[3,0]+=w
        g*=half*(d+n)/(c+n)
    # K(1-x) contains Gamma(h) Gamma(2-h) x^(h-2) (1-x)^(1-h)
    u[2,0]+=2*h.gamma()*(2-h).gamma()*B(2*h-2,2*h-2)/B(2*h,h)
    return Sys(B0,A,u.mid())

def reduce_v(h):
    # Output Y_i(v) v^p (1-v)^q for Y=(1,J,F+,F-)
    @lru_cache(None)
    def M(a):
        return prod((2*h+j)/(3*h+j)for j in range(a)) if a>=0 else prod((3*h+j)/(2*h+j) for j in range(a,0))
    @lru_cache(None)
    def W(m):
        if m==1:return {(1,0):C(1)}
        if m<=0:raise ValueError(m)
        P=defaultdict(int)
        c=3*h-2;d=2*h-2
        for (ix,j),x in W(m-1).items():
            y=x/(m-1)
            P[ix,j]+=x+j*y
            P[ix,j-1]-=j*y
            if ix==1:
                # r d_r J = [(1-c+d*r)*J+(c-1) M] / v
                P[1,j-1]+=(1-c+d)*y;P[1,j]-=d*y
                P[0,j-1]+=(c-1)*M(-2)*y
        return P
    @lru_cache(None)
    def J(a,m):
        out=defaultdict(int)
        for k in range(a+3):
            q=comb(a+2,k)*(-1)**k
            if k<m:
                for (ix,p),x in W(m-k).items():out[ix,p,-a-2]+=q*x
            else:
                for n in range(k-m+1):
                    out[0,0,n-a-2]+=q*comb(k-m,n)*(-1)**n*M(n-2)
        return out
    @lru_cache(None)
    def F(a,f):
        if a==-2:return {(f+1,0,0):C(1)}
        lam,t=(2-h,h-1) if f==1 else (h-1,1-h)
        out=defaultdict(int)
        for k,x in F(a-1,f).items():out[k]+=x*(2*h+a-1)/(3*h+a-1-lam)
        for k,x in J(a,1).items():out[k]+=x*t/(3*h+a-1-lam)
        return out
    @lru_cache(None)
    def inner(a,m,f,p,q):
        if not m:return {(0,p,q):C(1)}
        if not f:return {(ix,i+p,j+q):x for (ix,i,j),x in J(a,m).items()}
        return {(ix,i+p,j+q):x*2*(2*h-1)/(h-1) for (ix,i,j),x in F(a,f).items()}
    return inner

def take(S,n):
    return Sys(Mat([row[:n]for row in S.A.tolist()[:n]]),Mat([row[:n]for row in S.B.tolist()[:n]]),
               Mat(S.v.tolist()[:n]))

def inner_system(h,N):
    Y=basis_v(h,N)
    mass=B(h,h)
    @lru_cache(None)
    def moment(i,j,n):
        if n==1:return Mat([[B(h+i,h+j)/mass]])
        return integral(take(Y,n),h+i,h+j,N+32)/mass
    @lru_cache(None)
    def partial(ix,i,j):
        # v^i r^j / (1-v+t*v), recursive partial fractions.
        if i==j==0:return {(0,0,ix+1):C(1)}
        out=defaultdict(int)
        if i>0:
            out[0,-1,0]-=moment(i-1,j,ix+1)[ix,0]
            for (p,q,k),x in partial(ix,i-1,j).items():out[p,q-1,k]+=x
        elif i<0:
            out[0,0,0]+=moment(i,j,ix+1)[ix,0]
            for (p,q,k),x in partial(ix,i+1,j).items():out[p,q+1,k]+=x
        elif j>0:
            out[0,-1,0]+=moment(i,j-1,ix+1)[ix,0]
            for (p,q,k),x in partial(ix,i,j-1).items():out[p+1,q-1,k]-=x
        else:
            out[-1,0,0]+=moment(i,j,ix+1)[ix,0]
            for (p,q,k),x in partial(ix,i,j+1).items():out[p-1,q+1,k]-=x
        return out
    reduce=reduce_v(h)
    @lru_cache(None)
    def atom(*term):
        out=defaultdict(int)
        for (ix,i,j),x in reduce(*term).items():
            for k,y in partial(ix,i,j).items():out[k]+=x*y
        return out
    def system(a,b):
        mu=moment(0,0,4)
        S,_=first_cauchy(Y,h,h,mu,N)
        # first_cauchy returns the integral in the same normalization as mu.
        W=S.flip()
        p=[4,0,1,2,3]
        def perm(A):return Mat([[A[i,j] for j in p] for i in p])
        W=Sys(perm(W.A),perm(W.B),Mat([[W.v[i,0]]for i in p]))
        init=Mat([[C(1)]]+mu.tolist())
        def moments(a,b):
            return W.left(a,b,N+32)+analytic_left(W.flip(),b,a,N+32,init)
        return W,moments(a,b)
    return atom,system

def two_raw(b,T,N,pts=angles):
    return triple_raw(b,T,N,pts,inner_system(1+b,N))

if __name__=='__main__':
    ctx.prec=256
    T=load('two')
    from time import perf_counter
    for N in [50,90]:
        start=perf_counter()
        b=C('.024')
        H,P,r,s=compressed(T,b,red=inner_system(1+b,N)[0])
        print('minimum',r,s,sorted({k[2:4] for k in H if k[4]<0}))
        X=two_raw(b,T,N)
        print(N,perf_counter()-start,sum(X['0.5'].values()).str(24),sum(X['C_parameter'].values()).str(24),flush=True)
