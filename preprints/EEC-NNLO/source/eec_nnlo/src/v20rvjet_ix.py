"""Angular numerator of the triangle after contraction of line 1 in 013715."""
from v20rvjet_afinal import *
from v20rvjet_lambda import g1,g0,C0,Cw,D0
from v20jpent_tri import terms
def slope_i(j):
    return (-3*int(j==2),-3*int(j==1),1+3*int(j!=2),1+3*int(j!=1),1+3*int(bool(j)))
def ai(j):
    a,c,A,C,r=slope_i(j)
    n=3 if c else 2
    out=[]
    for k in range(6):
        w,W,u,U,h,f=[s.S.Half*int(i==k)for i in range(6)]
        p=w-W;v=u-U;Q0=w+W+u+U;R=w+W-u-U
        # m=w+u-2wu. Y=(u-w)J(z^-1), Z=(1-u-w)J((1-z)^-1).
        L=s.Matrix([[(a+c)*Q0,-a*(p-v),-c*(p+v)],
                    [(2+a+c)*(p-v),-(a+2)*Q0+4*(1+a)*h,-c*R],
                    [(2+a+c)*(p+v),-a*R,-(c+2)*Q0+4*(1+c)*f]])
        out.append(L[:n,:n])
    return tuple(out)

def ws(j,omega):
    a,c,A,C,r=slope_i(j)
    L,R,G,H,D,F=ai(j)
    n=L.rows;I=s.eye(n)
    M=L+I*A,R+I*C,D,F,0*I
    d=n*(2+int(omega));W=s.eye(d)
    X=[W[:n,:],W[n:2*n,:],s.zeros(n,d),s.zeros(n,d),W[2*n:,:]if omega else s.zeros(n,d)]
    T0=-M[0]*X[0]-M[1]*X[1]
    for i in range(1,n):X[i+1][i,:]=T0[i,:]/M[i+1][i,i]
    # Independent W0, W1, W_omega. W_u and W_(1-u) need only one component each.
    # Coefficients in dlog(t,1-t,u,1-u,1-tu,t+u-2tu).
    pairs={(0,1):(0,)*6,(0,2):(0,0,1,0,0,0),(0,3):(0,0,0,1,0,0),
           (1,2):(0,0,0,1,0,0),(1,3):(0,0,1,0,0,0),
           (0,4):(0,-1,0,0,1,0),(1,4):(1,-1,0,1,0,0),
           (2,4):(0,-1,0,1,0,0),(3,4):(0,-1,0,0,0,1)}
    out=[]
    for k,S in enumerate((2*I,5*I,G+I,H+r*I,-8*I,0*I)):
        def row(i):
            R0=S*X[i]
            for l in range(5):
                if i!=l:R0+=M[l]*(X[i]-X[l])*pairs[min(i,l),max(i,l)][k]
            return R0
        mat0=row(0).col_join(row(1))
        if omega:mat0=mat0.col_join(row(4))
        out.append(mat0)
    return M,X,tuple(out)

# A symmetric x-term derivative gives eta=1. The Gram term instead
# has A=2 and an extra alpha_0 multiplying the numerator.
@lru_cache(None)
def j1(nu,eta,g):
    a,i,k=nu;A=1-eta+g
    assert a==g
    c=1+a-A;s0=2+i+k-A
    v,G=gamma(((A,-1),(c,1),(s0,1)),((c+s0,2),))
    if eta==1:
        assert nu==(0,0,0) and not g
        delta=1+2*b
        # H_(1+2b,-b)=(1+2b)/(b(1-z))*(H_*-1).
        # Its z-derivative is -1/2 times the eta=1 Gauss kernel.
        HH=mix(shift(g1[0],times(Rm,-1),delta/b),
               shift(g1[1],times(Rm,-1),-delta/b),shift(base(0),c=-delta/b))
        S=rational(0,1,1)
        J=shift(mix(HH,shift(S[0],Et,delta),shift(S[1],Et,-delta)),times(R0,-1),-2)
        return v,G,J
    if not g:return v,G,lam(1,1+i,1+k)
    assert nu==(1,0,0)
    W=vecadd(move(g1,times(Tm,-1)),move(g0,c=-1),move(Cw,c=-1),
      move(vec(C0,rational(0,1,0)),T,-b),move(vec(D0,rational(0,1,1)),R0,b))
    W=move(W,times(T,-1),1/(1-b))
    # H_(2b-1,1-b)=1+(1-z)/2*H_(2b,1-b).
    M=vecadd(rational(-1,1,0),move(W,T))
    P=vecadd(move(M,times(R0,-1)),move(W,c=-1))
    return v,G,mix(W[1],shift(P[0],c=Q(-1,2)),P[1])
def eixp():
    return xp(True)
def us(j,omega):
    M,X,W=ws(j,omega)
    d=W[0].rows
    E=[kron(w,s.eye(6))+kron(s.eye(d),g)for w,g in zip(W,eixp()+(s.zeros(6),))]
    d*=6
    has4=(j==1 and omega)
    U=E[2:]if has4 else E[2:5]
    assert has4 or E[5].is_zero_matrix
    roots=len(U)
    F=[s.diag(*(roots*[L])) for L in (E[0]+E[4],E[1],E[5])]
    # roots 0,1,1/t and -t/(1-2t). 1-2t is signed, use dlog.
    for i in range(roots):
        for l in range(roots):
            if i==l:continue
            for k,h in enumerate(deltai(1,i,l)[1]):
                if h:
                    F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=h*U[l]
                    F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=h*U[l]
    return M,X,U,F
def deltai(stage,i,j):
    if i>j:
        c,m=deltai(stage,j,i);return -c,m
    if stage==0:
        return {(0,1):(-1,(0,)*6),(0,2):(-1,(0,0,1,0,0,0)),(0,3):(-1,(0,0,0,1,0,0)),
             (1,2):(1,(0,0,0,1,0,0)),(1,3):(1,(0,0,1,0,0,0)),
             (0,4):(-1,(0,-1,0,0,1,0)),(1,4):(-1,(1,-1,0,1,0,0)),
             (2,4):(-1,(0,-1,0,1,0,0)),(3,4):(-1,(0,-1,0,0,0,1))}[i,j]
    if stage==1:
        return {(0,1):(-1,(0,)*3),(0,2):(-1,(-1,0,0)),(1,2):(-1,(-1,1,0)),
             (0,3):(1,(1,0,-1)),(1,3):(1,(0,1,-1)),(2,3):(1,(-1,2,-1))}[i,j]
    return (Q(0),Q(1),Q(1,2))[i]-(Q(0),Q(1),Q(1,2))[j],()

