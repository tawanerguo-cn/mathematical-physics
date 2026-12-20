"""Angular moment at fixed u,z and its push in u, including both collision terms."""
from v20rvjet_abox import *
from v20rvjet_rat import N as CAP

def slopes(j):return ((3,3),(3,0),(0,3))[j]
@lru_cache(None)
def basis(j):
    a,c=slopes(j)
    return [0]+([1]if a else [])+([2]if c else [])
@lru_cache(None)
def amatrix(j):
    a,c=slopes(j)
    D=basis(j)
    mats=[]
    for k in range(6): # u,1-u,z,1-z,u-z,1-u-z
        d=[s.S.Half*int(i==k)for i in range(6)]
        u,U,z,Z,h,f=d
        p=u-U;v=z-Z;Q=u+U+z+Z;r=u+U-z-Z
        L=s.Matrix([[(a+c)*Q,a*(p-v),-c*(p+v)],
                    [-(2+a+c)*(p-v),-(a+2)*Q+4*(1+a)*h,c*r],
                    [(2+a+c)*(p+v),a*r,-(c+2)*Q+4*(1+c)*f]])
        mats.append(L.extract(D,D))
    return tuple(mats)

def boxmat():
    # dlog(t,1-t,z,1-z,1-tz)
    out=[]
    for i in range(5):
        A=s.zeros(4)
        A[1,1]=Ep[i];A[2,2]=Bv[i];A[3,3]=Lp[i]
        for k in range(3):
            A[3,k]=(sum_l[k][i]-Lp[i])*(1 if not k else -1)
        out.append(A)
    return out

def system_u(j):
    A,B,C,D,M,H=amatrix(j)
    n=A.rows;I=s.eye(n)
    V=[A+I,B+I*(1+3*int(j!=0)),M,H,-8*I]
    d=2*n+n-1
    K=s.eye(d)
    Y=[K[:n,:],K[n:2*n,:],s.zeros(n,d),s.zeros(n,d),None]
    for k in range(1,n):
        i=basis(j)[k]
        Y[i+1][k,2*n+k-1]=1
    Y[4]=sum((w*x for w,x in zip(V[:4],Y[:4])),s.zeros(n,d))/8
    out=[]
    # r=(0,1,z,1-z,1/t), dlog differences in bases E1...Er, 1-t(1-z)
    roots={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),(0,4):(-1,0,0,0,0,0),
       (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),(1,4):(-1,1,0,0,0,0),
       (2,4):(-1,0,0,0,1,0),(3,4):(-1,0,0,0,0,1)}
    for k,S in enumerate((-8*I,0*I,C+I*(1-3*int(j==2)),D+I*(1-3*int(j==1)),0*I,0*I)):
        def row(i):
            R=S*Y[i]
            for l in range(5):
                if i==l:continue
                if {i,l}=={2,3}:
                    assert (V[l]*(Y[i]-Y[l]))[basis(j).index(i-1),:].is_zero_matrix
                    continue
                R+=V[l]*(Y[i]-Y[l])*roots[min(i,l),max(i,l)][k]
            return R
        W=row(0).col_join(row(1))
        for l in range(1,n):W=W.col_join(row(1+basis(j)[l])[l,:])
        out.append(W)
    return tuple(V),Y,tuple(out)

def gamma_series(a,d):
    if any(i<=0 and j==0 for i,j in d):return [s.S.Zero]*(N+1)
    v,G=gamma(a,d)
    w=(v*b).series(N)
    assert min(w,default=0)>=0
    return [s.expand(sum((reg(G)[i-k]*x for k,x in w.items()if k<=i),s.S.Zero))for i in range(N+1)]
def im(p,n,a,m):
    # p=n+p*b and exponent m+a*b on W
    return gamma_series(((1,1),(n,p),(1+m,1+a),(-n-m,-a-p)),((1-n,1-p),(-m,-a),(1+n+m,1+a+p)))
def initial_u(j):
    a,c=slopes(j)
    n=1+3*int(j!=0)
    Y=basis(j)
    q=[]
    for tag,pp,ss,vv in [(1,1,a,c),(-1,n,c,a)]:
        w=gamma_series(((0,pp+ss),(1,(n if tag==1 else 1)+vv)),((1,1+n+a+c),))
        d=im(pp,0,ss,0)if ss else [s.S.Zero]*(N+1)
        f=im(pp,1,ss,-1)if ss else [s.S.Zero]*(N+1)
        h=im(pp,0,ss,-1)if ss else [s.S.Zero]*(N+1)
        row=[]
        for k in Y:
            y=k==(1 if tag==1 else 2)
            row.append([s.expand(tag*(w[i]+(f[i]-h[i] if y else d[i])))for i in range(N+1)])
        edge=[s.expand(tag*(w[i]+f[i]))for i in range(N+1)]
        q.append((row,edge))
    z=q[0][0]+q[1][0]+[q[l-1][1]for l in Y[1:]]
    v=[s.Matrix(t)for t in zip(*z)]
    U,B,M=system_u(j)
    assert all((B[4]*x).applyfunc(s.expand).is_zero_matrix for x in v)
    return v

if __name__=='__main__':
    for j in range(3):
        U,B,M=system_u(j)
        t,z=s.symbols('t z')
        F=M[0]/t+M[1]/(t-1)-M[4]*z/(1-t*z)-M[5]*(1-z)/(1-t*(1-z))
        G=M[2]/z+M[3]/(z-1)-M[4]*t/(1-t*z)+M[5]*t/(1-t*(1-z))
        assert (F*G-G*F).applyfunc(s.cancel).is_zero_matrix
        print(j,'init',initial_u(j)[0],flush=True)
