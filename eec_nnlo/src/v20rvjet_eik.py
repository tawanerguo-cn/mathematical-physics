"""Eikonal two-mass triangle N=(0,3,7,15) in the FFf projection."""
from v20rvjet_spin import *
def zeros(m,n):return Mat(m,n)

@lru_cache(None)
def column(n,i):return Mat([[int(i==j)]for j in range(n)])

def xpush(a,l,m):
    """Push x^l(1-x)^m (1-tx)^(-a) H(rx); H is normalized to H(1)=1."""
    s=l+m-a
    I=eye(2)
    J=Mat([[-a,a-s],[0,0]])
    K=Mat([[a-s,s-a],[0,0]])
    R=[l*I+J,m*I,-a*I,K]
    # Coefficients in dlog(t,1-t,u,1-u,1-tu)
    t=(1,0,0,0,0);r=(1,0,0,1,-1)
    pairs={(0,1):(0,0,0,0,0),(0,2):(-1,0,0,0,0),(0,3):(-1,0,0,-1,1),
           (1,2):(-1,1,0,0,0),(1,3):(-1,1,0,-1,0),(2,3):(-1,1,1,-1,0)}
    Y=[Mat([[1,0,0,0,0],[0,1,0,0,0]]),None,
       Mat([[0,0,1,0,0],[0,0,0,1,0]]),Mat([[0,0,0,0,1],[0,0,0,0,0]])]
    Y[1]=-(R[0]*Y[0]+R[2]*Y[2]+R[3]*Y[3])/m
    ans=[]
    for k in range(5):
        H=I*(-a*t[k])+(J+K)*r[k]
        def part(i):
            z=H*Y[i]
            for j in range(4):
                if i!=j:z+=R[j]*(Y[i]-Y[j])*pairs[min(i,j),max(i,j)][k]
            return z
        ans.append(stack(stack(part(0),part(2)),Mat([[1,-1]])*part(3)))
    return ans,Mat([[1,0]])*(Y[0]-Y[1])

def double_push(b,A,l,m,j,M0,ij,N):
    h=1+b;d=6+8*b
    a=A-b
    M=1+M0+(1+3*j)*b+half**(N//2)
    s=l+m-a
    (T,V,U,W,X),row=xpush(a,l,m)
    if not j:
        G=Sys(zeros(1,1),zeros(1,1),Mat([[1]]));fa=C(1);fb=C(0)
    else:
        fa=ij[0]+3*b;fb=ij[1]-3*b
        G=gauss(-fa,-fb,h)
    g=G.A.nrows()
    Ig=eye(g);I=eye(5*g)
    U0=I*h+kron(U,Ig)+kron(eye(5),G.A)
    U1=I*M+kron(W,Ig)+kron(eye(5),G.B)
    U2=kron(X,Ig)-I*d
    D=kron(T,Ig);F=kron(V,Ig)
    AA=blocks(D,U2,0*I,D-U0-U1)
    BB=blocks(F,0*I,U0,F+U1+U2)
    O=U1.solve(Mat([u+v for u,v in zip(U0.tolist(),U2.tolist())]))+Mat([u+[0]*(g*5)for u in I.tolist()])
    rec=kron(row,column(g,0).transpose())*O
    total=zeros(10*g,1)
    for exp in (C(0),-a):
        y=M+1+exp
        if j:
            z=h+y+fa+fb
            w=h.gamma()*y.gamma()*z.gamma()*(h+y+fa).rgamma()*(h+y+fb).rgamma()
            v=Mat([[w],[w*fa*fb/(z-1)]])
        else:v=Mat([[B(h,y)]])
        X0=Mat([[-(s-a)/a],[1]]) if exp==0 else Mat([[(s-a)*B(s-a,a)],[0]])
        Y0=X0*B(l+exp,C(m+1))
        v=stack(kron(Y0,v),zeros(8*g,1))
        err=AA*v-v*exp
        assert max(float(abs(q[0]).mid())for q in err.tolist())<1e-22,(A,l,m,j,M0,ij,exp,err)
        val=v
        K=eye(10*g)
        for n in range(1,N):
            v=(((exp+n)*K-AA).solve(((exp+n-1)*K-AA-BB)*v)/2).mid()
            val+=v
        total+=val*half**exp
    return Sys(AA,BB,total),rec

def direct(b,A,l,m,M0,N=70,ij=None):
    h=1+b;d=6+8*b
    a=A-b
    M=1+M0+(4 if ij else 1)*b;s=l+m-a
    total=C(0)
    for exp in (C(0),-a):
        c=-(s-a)/a if exp==0 else (s-a)*B(s-a,a)
        for n in range(N):
            z=n+exp
            p=d+z
            if ij:
                # Direct H(z) series. At fixed z sum, the angular moment
                # reduces to the four-state convolution already tested.
                U=convolution(h,M+z,ij[0]+3*b,ij[1]-3*b,p,2*N+24).v[0,0]
            else:U=B(h,M+z)*half.hypgeom_2f1(p,h,h+M+z)
            X=B(l+z,C(m))*half.hypgeom_2f1(a,l+z,l+m+z)
            total+=c*half**z*U*X
            c=c*(s+n)/(1+a+n)if exp==0 else c*(s-a+n)/(1+n)
    return total
if __name__=='__main__':
    ctx.prec=256
    b=C('.024')
    for j in (0,1):
        for A,l,m in [(1,1,2),(1,3,1),(0,1,1)]:
            t=time.time();F,R=double_push(b,A,l,m,j,2,(2,0),122)
            z=(R*F.v)[0,0]
            print('time',time.time()-t,j,A,l,m,z.str(24),flush=True)
            if not j:print('direct',direct(b,A,l,m,2,94).str(24),flush=True)

