"""Rational coefficients multiplying a shared nine-component lower basis."""
from v20rb7_edge import *

def join(*xs):
    return Mat([sum(rows,[])for rows in zip(*(x.tolist()for x in xs))])

def diag(a,b):
    return blocks(a,Mat(a.nrows(),b.ncols()),Mat(b.nrows(),a.ncols()),b)

def plus(f,g):
    return Sys(diag(f.A,g.A),diag(f.B,g.B),stack(f.v,g.v))

def origin(h,lo):
    p,n,a,l,T=lo
    P=2*h+1+p;A=h+a;S=2*h+l;T=4*h+2+T
    ratio=((-A).gamma()*(P+A).gamma()*P.rgamma()*(n+A).gamma()/factorial(n-1)
           *T.gamma()*(T+A).rgamma()/B(A,S-A))
    return [(C(0),Mat([[1],[0],[0]])),(A,Mat([[1],[A],[A*A]])*ratio)]

class Lower:
    def __init__(self,h,N,indices,provider=contig,stream=False):
        self.h=h
        kernels={k for t in indices for k,w in face_specs(t)}
        lo=min(k[0]for k in kernels),1,min(k[2]for k in kernels),max(k[3]for k in kernels),max(k[4]for k in kernels)
        self.lo=lo
        base=master(h,lo,N)
        cont=provider(h,lo,base)
        @lru_cache(256 if stream else None)
        def spec(k):
            p,n,w,l,T=k
            v=T+1-n
            fac=mult(h,w)*mult(h,l-w)/mult(2*h,l)*factorial(n-1)/mult(4*h+v+1,n)
            return {(j-p,i):q*fac for (j,i),q in cont(*k).items()}
        @lru_cache(256 if stream else None)
        def face(t):
            out=defaultdict(lambda:C(0))
            for k,c in face_specs(t):
                for j,w in spec(k).items():out[j]+=w*c
            return out
        self.face=face
        j0=-max(k[0]for k in kernels)if stream else min(j for t in indices for j,i in face(t))
        self.j0=j0
        base=base.wt(0,j0-2*h-1)
        self.base=base
        self.m=[]
        self.levels={}
        self.mats={}
        F=base
        I=eye(3)
        self.seeds=origin(h,lo)
        for pi in [0,1]:
            active=[t for t in indices if t[0]=='B' and self.d(t)%2==pi]
            if not active:continue
            if stream:
                # Each integer shift increases the degree in L by at most one.
                p0,n0,a0,s0,t0=lo
                m=max(self.d(t)//2-p0+t0-t[2]+s0-min(t[3],t[4])-a0-j0 for t in active)
            else:m=max(self.d(t)//2+max(j for j,i in face(t))-j0 for t in active)
            self.levels[pi]=m
            a=2*h+C(pi)/2+m
            z=base.euler(a,1,N).v
            self.seeds=[(e,stack(w,Mat(w.tolist()[:3])/(a+e)))for e,w in self.seeds]
            old=F.A.nrows();self.mats[pi]=old
            F=Sys(blocks(F.A,Mat(old,3),join(I,Mat(3,old-3)),-a*I),
                  diag(F.B,Mat(3,3)),stack(F.v,Mat(z.tolist()[:3])))
        self.F=F
        self.dim=F.A.nrows()
        self.Z=Mat(3,self.dim)
        self.front=join(I,Mat(3,self.dim-3))

    @staticmethod
    def d(t):return t[2]+t[5]+t[6]+2

    @lru_cache(None)
    def proj(self,pi,k,j):
        if j:
            a=self.proj(pi,k,j-1)
            b=self.proj(pi,k+1,j-1)
            out=[self.Z]*max(len(a),len(b)+1)
            for i,v in enumerate(a):out[i]+=v
            for i,v in enumerate(b):
                out[i]-=v
                out[i+1]+=v
            return out
        I=eye(3)
        if k==self.levels[pi]:
            i=self.mats[pi]
            return [join(Mat(3,i),I,Mat(3,self.dim-i-3))]
        a=2*self.h+C(pi)/2+k
        F=self.base
        X=(F.A+a*I).inv()
        L=X*(F.A+F.B+(a+1)*I)
        b=self.proj(pi,k+1,0)
        out=[self.Z]*(len(b)+1)
        out[1]=X*self.front
        for i,v in enumerate(b):
            y=L*v
            out[i]+=y;out[i+1]-=y
        return out

    @lru_cache(None)
    def coefficient(self,t):
        out=defaultdict(lambda:Mat(1,self.dim))
        if t[0] in ('F','U'):
            for (j,i),v in self.face(t).items():
                out[j-self.j0][0,i]+=v
            return dict(out)
        d=self.d(t)
        vals=defaultdict(lambda:Mat(1,3))
        for (j,i),v in self.face(t).items():vals[j-self.j0][0,i]+=v/2
        for j,row in vals.items():
            for k,F in enumerate(self.proj(d%2,d//2,j)):
                out[k]+=row*F
        return dict(out)

    def clear(self):
        self.proj.cache_clear()
        self.coefficient.cache_clear()

def upper_data(h,seed,lower):
    p,v,u,d=seed
    P=2*h+1+p;A=h+u;D=h+d;nu=4*h+v
    K=A+D+nu
    U=Mat([[A-1,-K],[0,P-nu-2]])
    V=Mat([[0,0],[A,1-P-A-D]])
    out=defaultdict(lambda:Mat(2,lower.dim))
    for spec,row,x,j,c in forcing(h,seed):
        for k,t in lower.coefficient(spec).items():
            w=stack(t,0*t)if row==0 else stack(0*t,t)
            out[j+k]+=w*c
            if x:out[j+k+1]-=w*c
    return U,V,out

def sylvester(U,A,c):
    n=A.nrows()
    K=Mat(2*n,2*n)
    for i in range(2):
        for j in range(n):
            for l in range(n):K[n*i+j,n*i+l]+=A[l,j]
            for t in range(2):K[n*i+j,n*t+j]-=U[i,t]
    rhs=Mat([[z]for row in c.tolist()for z in row])
    try:
        R=K.solve(rhs)
    except ZeroDivisionError:
        if all(z.is_zero()for row in rhs.tolist()for z in row):return 0*c
        from scipy.linalg import qr
        import numpy as np
        q=np.array(K.tolist(),complex)
        ii=qr(q.T,pivoting=True)[2][:-1].tolist()
        jj=qr(q,pivoting=True)[2][:-1].tolist()
        V=Mat([[K[j,i]for i in jj]for j in ii]).solve(Mat([[rhs[j,0]]for j in ii]))
        R=Mat(2*n,1)
        for i,j in enumerate(jj):R[j,0]=V[i,0]
        err=K*R-rhs
        assert max(abs(z)for row in err.tolist()for z in row)<1e-35
    return Mat([[R[n*i+j,0]for j in range(n)]for i in range(2)])

def gauge(U,V,F,S):
    # T=Y+sum_j L^j H_j X.
    H={}
    A=F.A+F.B
    B=U+V
    I=eye(A.nrows())
    for j in range(max(S),0,-1):
        H[j]=T=sylvester(B,A+j*I,S[j])
        S[j-1]+=T*(F.B+j*I)-V*T
    assert min(S)>=-1
    return H,S[0]+S[-1],-S[-1]

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or (357,)
    ctx.prec=420
    h=C('1.043')
    start=time.monotonic()
    tab=compile2(inputs(ids))
    keys,res,pol=descend(h,tab)
    seed=canonical(h,pol,res)
    print('seed',seed,len(res),time.monotonic()-start,flush=True)
    specs={k[0]for k in res if k[0][0]!='T'}|{q[0]for q in forcing(h,seed)}
    low=Lower(h,135,specs)
    U,V,M=upper_data(h,seed,low)
    print('lo',low.lo,low.j0,low.levels, sorted(M),time.monotonic()-start,flush=True)
    H,A,D=gauge(U,V,low.F,M)
    print('gauge',len(H),time.monotonic()-start,flush=True)




