"""Euler transforms for e^(-P) g^(-i), with the f pole absent."""
from v20rb14_Dsys import *
from v20rv_fuchs import blocks,stack
from v20rb7_48red import monomial

def join(A,B):return Mat([r+s for r,s in zip(A.tolist(),B.tolist())])
def left_mom(f,a,m,N):
    d=f.A.nrows();I=eye(d);Z=Mat(d,d)
    z=f.euler(a+m,1,N).v
    F=Sys(blocks(f.A,0*I,I,-(a+m)*I),blocks(f.B,0*I,0*I,0*I),
          stack(f.v,Mat(z.tolist()[:d])))
    M={m:[join(Z,I)]}
    for k in range(m-1,-1,-1):
        V=(f.A+I*(a+k)).inv()
        W=V*(f.A+f.B+I*(a+k+1))
        row=join(V,Z)
        M[k]=[row]+[W*v for v in M[k+1]]
        M[k][1]-=row
    return F,M

def right_mom(f,a,b,m,N):
    d=f.A.nrows();I=eye(d);Z=Mat(d,d)
    F=f.euler(a+m,b,N)
    A=f.A+I*(a+m)
    R=(A+f.B+b*I).inv()
    U=R*A
    V=R*f.B
    M={m:[join(I,Z)],m+1:[join(Z,-V),join(U,V)]}
    for i in range(m-1,-1,-1):
        Q0=(f.A+I*(a+i)).inv()
        L=I+b*Q0;H=I+Q0*(f.B+I);P=H+b*Q0
        row=[Mat(d,2*d)for k in range(len(M[i+1])+1)]
        for k,w in enumerate(M[i+1]):
            row[k]+=L*w
            row[k+1]+=H*w
        for k,w in enumerate(M[i+2]):row[k+int(i+2!=m+1)]-=P*w
        M[i]=row
    return F,M

def regularE(h,keys,N,debug=False,*,kernel=False):
    eta=2*h+1
    a0=min(q[3]for q in keys);b0=min(q[4]for q in keys)
    X=AP([0,1]);L=AP([1,-1]);one=AP([1])
    @cache
    def vol(a,b):return mult(h,a)*mult(h,b)/mult(2*h,a+b)
    @cache
    def avg(i,a,b):
        if not i:return one*vol(a,b),AP([])
        if i==1:
            if a>a0:
                z=avg(1,a-1,b)
                return (L*z[0]+X*vol(a,b),L*z[1])
            if b>b0:
                z=avg(1,a,b-1)
                return (X*(z[0]-vol(a+1,b-1)),X*z[1])
            return (AP([]),one)
        c=i-1;A=h+a;B=h+b
        u=((A+2*c-1)*X-(B-c)*L)*(1/C(c))
        v=(1-A-c)*X*(1/C(c))
        return tuple(p*u+q*v for p,q in zip(avg(c,a,b),avg(c-1,a,b)))
    a=h+a0;b=h+b0;M=vol(a0,b0)
    base=Sys(Mat([[0,0],[-a*M,a]]),Mat([[0,0],[a*M,-a-b]]),
             Mat([[1],[vol(a0+1,b0)*half.hypgeom_2f1(1,b,a+b+1)]]))
    pmax=max(p+max(w.degree()for w in avg(i,a,b))for p,i,n,a,b,d in keys)
    base=base.wt(0,-eta-pmax)
    d0=min(q[-1]for q in keys)
    m=max(d-d0+pmax-p for p,i,n,a,b,d in keys)
    n0=min(q[2]for q in keys)
    c0=min(p+i-n for p,i,n,a,b,d in keys)
    rmax=max(p+i-c0+m-d+d0-n0 for p,i,n,a,b,d in keys)
    reg=C('1e-26'if N<200 else '1e-32')
    if kernel:return base,avg,(pmax,d0,m,n0,c0,rmax,reg)
    F,W=left_mom(base,3*h+d0+reg,m,N)
    G,R=right_mom(F,n0+2*reg,eta+c0+3*reg,rmax,N)
    if debug:print('E powers',pmax,d0,m,n0,c0,rmax,flush=True)
    @cache
    def interior(i,p,a,b,d):
        out=[Mat(1,4)for _ in range(m-d+d0+1)]
        for j,y in enumerate(avg(i,a,b)):
            for k,v in enumerate(y.coeffs()):
                if v.is_zero():continue
                for t,c in enumerate(monomial(0,pmax-p-k).coeffs()):
                    for l,r in enumerate(W[d-d0+t]):
                        out[t+l]+=Mat([r.tolist()[j]])*(v*c)
        return out
    @cache
    def right(n,c):
        m=c-n-c0
        out=[Mat(4,G.A.nrows())for _ in R[n-n0]]
        for j in range(m+1):
            for k,M0 in enumerate(R[n-n0+j]):out[k]+=M0*(comb(m,j)*(-1)**j)
        return out
    def rows(q):
        p,i,n,a,b,d=q
        out=[Mat(1,G.A.nrows())for _ in R[n-n0]]
        for j,v in enumerate(interior(i,p,a,b,d)):
            for k,w in enumerate(right(n+j,p+i+j)):
                out[j+k]+=v*w
        return [AP(list(z))(L)for z in zip(*(r.entries()for r in out))]
    return G,rows

