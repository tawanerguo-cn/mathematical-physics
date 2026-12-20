"""Projective (P,v) factorization and conditional angular moments of real one-loop splitting traces."""
from v20rvjet_line import *
from collections import Counter
from itertools import product
from math import comb
def standard(E,N):
    back=N==(0,1,7)
    M=(0,3,7)if back else N
    masks=tuple({6:3,7:7,14:11}.get(e,-1)for e in E)if back else E
    if M not in simple+((0,3,7),(0,3,11)):return
    if not set(masks)-{3,7,11}:return M,back
@lru_cache(None)
def grouped():
    T=defaultdict(Poly)
    for c,E,N,raw in rows():
        choice=standard(E,N)
        if not choice:continue
        NN,back=choice
        for (core,k,X,Z,A,nu,eta),d,w in lower(E,N,raw):
            if back:nu=nu[::-1];core=core[::-1];X=X[::-1];Z=Z[::-1]
            p,q,r=core
            assert min(q,r,*X)>=0 and Z[:2]==(0,0)
            powers=Z[2]+(sum(eta)+len(eta) if N==(0,3,11)else 0)
            assert sum(X)-powers==1+(sum(eta)+len(eta) if N==(0,7,15)else 0)
            connected=int(any(e>=8 for e in E+N))
            T[(c,connected,NN),(core,X,powers,A,nu,eta)]+=Poly([0]*d+[w])
    return [(name,key,w)for (name,key),w in T.items() if w]

def jacobi(b):
    h=1+b
    @lru_cache(None)
    def average(i,j,u,m,v,n):
        # Average w^i(1-w)^j at fixed T against T^(u+mb-1)(1-T)^(v+nb-1).
        # w=T(1-v0)+(1-T)v0+2 sqrt(T(1-T)v0(1-v0)) cos(phi).
        r=defaultdict(lambda:C(0))
        U=u+m*b;V=v+n*b
        for k in range(j+1):
            d=i+k
            for z in range(d//2+1):
                even=prod((C(2*l+1)/(2*h+2*l)for l in range(z)),start=C(1))
                g=(-1)**k*comb(j,k)*comb(d,2*z)*4**z*even
                a=d-2*z
                for l in range(a+1):
                    f=g*comb(a,l)*B(U+l+z,V+a-l+z)
                    for t in range(l+z+1):
                        r[a-l+z+t]+=(-1)**t*comb(l+z,t)*f
        return r
    return average

def spin(b,N,A0,nu,eta):
    A=A0-b
    if N==(0,3,7):
        i,j,k=nu
        return A.gamma()*B(1+i-A,2+j+k-A)*B(C(1+j),C(1+k)),(A0,j,k)
    x=nu[0]+1-A-sum(z+1 for z in eta)
    y=nu[-1]+1-A
    z=nu[1]+1 if len(nu)==3 else 0
    w=A.gamma()*x.gamma()*y.gamma()*(x+y+z).rgamma()
    return w*C(z).gamma() if z else w,None
def assemble(b,mode=None):
    H=jacobi(b)
    out=defaultdict(lambda:defaultdict(lambda:C(0)))
    for name,(core,X,u,A0,nu,eta),weight in grouped():
        color,connected,N=name
        if mode and not mode(name):continue
        p,q,r=core;x,y,z=X
        spinpart,s=spin(b,N,A0,nu,eta)
        val=spinpart*sum(c*(4+2*b)**i for i,c in enumerate(weight.coeffs()))
        pair=N[-1] in (3,11)
        if pair:p-=A0
        for det in range(3):
            j=int(det!=0)
            a=x+y-u+2-j
            B0=z+j
            if not j:
                for l,g in H(q,r,x+2,4,y+2,4).items():
                    key=(2+a+p,5+int(pair),2+B0+q+r,B0+l,None,s,sum(X)-u-1)
                    out[key][name]+=g*val
            else:
                xx,yy,qq,rr=(x,y,q,r) if det==1 else (y,x,r,q)
                for i in range(yy+1):
                    for k in range(rr+1):
                        key=(2+a+p,5+int(pair),2+B0+q+r,B0,(xx+1+i,qq+k),s,sum(X)-u-1)
                        out[key][name]+=val*((-1)**(i+k)*comb(yy,i)*comb(rr,k))
    return out
def convolution(h,M,A,B0,d,N):
    from v20rv_fuchs import blocks,stack
    # Integrate u^(h-1) (1-u)^(M-1) G(-A,-B0;h;u) (1-u*t)^(-d).
    G=gauss(-A,-B0,h)
    I=eye(2)
    L=I*h+G.A
    R=L+G.B+I*M
    z=h+M+A+B0
    w=h.gamma()*M.gamma()*z.gamma()*(h+M+A).rgamma()*(h+M+B0).rgamma()
    v=Mat([[w],[w*A*B0/(z-1)]])
    s0=v;s1=v*0
    for n in range(N):
        v=((R+I*n).solve(L*v+v*n)*((n+d)/(2*n+2))).mid()
        s0+=v;s1+=v*(n+1)
    return Sys(blocks(I*0,I,I*0,I-R),blocks(I*0,I*0,-L*d,R-I*(1+d)-L),stack(s0,s1))
def evaluator2(b,N):
    h=1+b
    @lru_cache(None)
    def V(M,j,shift):
        d=5+8*b+shift
        if j is None:
            x=1+M+b
            return B(x,h),gauss(d,h,x+h)
        A=j[0]+3*b;B0=j[1]-3*b
        x=1+M+4*b
        return B(h+A,h+B0),convolution(h,x,A,B0,d,N)
    @lru_cache(None)
    def kernel(M,j,s,shift):
        w,U=V(M,j,shift)
        if s is None:return w,U
        a,c,d=s
        J=gauss(a-b,c+1,c+d+2)
        return w,product_sys(U,J)
    def evaluate(key):
        a,ab,c,M,j,s,shift=key
        v,X=kernel(M,j,s,shift)
        d=half**(N//2)
        return v*X.beta(c+2*b+d,a+ab*b+d,N)
    return evaluate
def solve2(b,N=112,mode=None):
    rows=assemble(b,mode)
    out=defaultdict(lambda:C(0))
    E=evaluator2(b,N)
    for key,D in rows.items():
        x=E(key)
        assert x.is_finite(),key
        for c,v in D.items():out[c]+=v*x
    return {c:v*norm(b)*(1+b).rgamma()for c,v in out.items()}
if __name__=='__main__':
    ctx.prec=242;b=C('.024')
    print('rows',len(grouped()),'keys',len(assemble(b)),flush=True)
    for N in (100,164):
        t=time.time();V=solve2(b,N)
        print('time',time.time()-t,flush=True)
        for k,w in sorted(V.items()):print(k,w.str(16),flush=True)

