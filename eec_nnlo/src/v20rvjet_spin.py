"""Generic three-power spherical average and rank-six Euler transform."""
from v20rvjet_rotate import *
from v20rv_fuchs import blocks,stack

def spherical(h,a,p,q,N):
    """Integral dw [w(1-w)]^(h-1) w^a T^p (1-T)^q. Angle u=0 means T=w."""
    # State (Y_a, u dY_a/du, Y_(a-1)).
    L=h+p+a-1
    K=2*h+p+q+a-1
    def residue(u):
        return Mat([[0,1-u,0],
                    [-a*(2*h+a-1)*u,1-u-h*(1-2*u),a*(h+a-1)*u],
                    [-K*(1-2*u),2*K*(1-u)/a,L-(2*h+p+q+2*a-2)*u]])
    A=residue(0);D=-residue(1)
    I=eye(3)
    def branch(exp,vec):
        w=vec
        for n in range(1,N):
            vec=(((exp+n)*I-A).solve(((exp+n-1)*I-A-D)*vec)/2).mid()
            w+=vec
        return w*half**exp
    z=B(h+p+a,h+q)
    y=B(L,h+q)
    w=branch(C(0),Mat([[z],[0],[y]]))
    # Collision of the first two chord factors. Coefficient from Gauss at q=0.
    v=h.gamma()*(h+a-1).gamma()*(h+p).gamma()*(-L).gamma()*(1-a).rgamma()*(-p).rgamma()*(h+L).rgamma()
    if v!=0:w+=branch(L,Mat([[0],[0],[v]]))
    return Sys(A,D,w)
def folded(G,h,M,d,N):
    I=eye(G.A.nrows())
    L=h*I+G.A
    R=L+G.B+I*M
    v=G.left(h,M,N)+G.flip().left(M,h,N)
    s0=v;s1=v*0
    for n in range(N):
        v=((R+I*n).solve(L*v+v*n)*((n+d)/(2*n+2))).mid()
        s0+=v;s1+=v*(n+1)
    return Sys(blocks(I*0,I,I*0,I-R),blocks(I*0,I*0,-L*d,R-I*(1+d)-L),stack(s0,s1))

if __name__=='__main__':
    ctx.prec=235
    b=C('.024')
    h=1+b
    for a,p,q in [(2+3*b,1-3*b,C(0)),(-C(1),1+3*b,2+3*b),(C(2),C(-1),3*b)]:
        S=spherical(h,a,p,q,150)
        T=spherical(h,a,q,p,150)
        print((a,p,q),S.v[0,0].str(14),T.v[0,0].str(14))
        if q==0:
            V=gauss(-a,-p,h).flip().v[0,0]*B(h+a,h+p)
            print('delta', (S.v[0,0]-V).str(8))
            d=5+8*b;M=h+3*b
            R=folded(T,h,M,d,143)
            K=convolution(h,M,a,p,d,143)
            print('folded', (R.v[0,0]-K.v[0,0]*B(h+a,h+p)).str(8))

