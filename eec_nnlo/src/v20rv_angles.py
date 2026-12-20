"""Nine angles and three open-interval moments of 1+3 boxes via two Frobenius expansions."""
from v20rv_bquad import *
from v20rv_mrun import angles as inputs
from v20rv_run import point
from flint import acb_poly as P
angles=inputs[:-1]
moments=['C_parameter','M0','M1','C_openFP']
observables=angles+moments
def shape(b,s,i,N):
    # Use t=s_i-delta_i in every term (here denoted by s).
    h=1+b
    p=4*h-2
    H=h+int(i!=1)
    a=2-3*h+int(i==2)
    c=p+H-s
    X=s+a
    t=p+1-s
    Delta=p-X
    weight=h if i==1 else -1 if i==2 else 1
    W=B(p-s,H)*weight
    # Right endpoint. The regular branch is obtained by incomplete half-interval moments.
    Ga=gauss(a,H,c)
    J=Ga.left(t,X,N+32)+Ga.flip().left(X,t,N+32)
    y=J[0,0];v=J[1,0]
    A=[];u=W
    for j in range(N):
        A.append(u*y)
        q=t-j-1
        r=(q+X)*y+v
        q1=q+1-c
        v=((q+X-a-H)*v-a*H*y)/q1
        y=(r-v)/q
        u*= (j-p)/(j+1)
    # Right singular branch
    T=series(a,H,c,N)*binom(X-1,N)
    def weights(r,e,x):
        out=[]
        for j in range(N):
            out.append(x)
            x*= (r+j)/(e+j)
        return out
    V=weights(1-s,1+t,B(-t,p+1)*W)
    z=P([T[j]*V[j] for j in range(N)])
    # Left endpoint. The two terms have Mellin powers X and p.
    R=binom(-s,N)
    def near(u,v,w,xx,f):
        L=series(u,v,w,N)*R
        T=weights(xx,xx+p+1,B(xx,p+1)*f*weight)
        return P([L[j]*T[j]for j in range(N)])
    f=near(a,H,1-Delta,X,H.gamma()*Delta.gamma()*(H+Delta).rgamma())
    g=near(H+Delta,p-s,1+Delta,p,(p-s).gamma()*(-Delta).gamma()*a.rgamma())
    return [(s-4*h+int(i==2),f),
            (3*b-1,g),(b,P(A)),(5*h-2-s,z)]

def pieces(b,s,i,N):
    A=shape(b,s,i,N)
    return [(v,(p*binom(b if j<2 else -5*(1+b),N)).truncate(N))
            for j,(v,p) in enumerate(A)]

def halves(A):
    return [sum((C(z)**v)*P0(C(z))for v,P0 in A[:2])if float(z)<=.5 else
            sum(((1-C(z))**v)*P0(1-C(z))for v,P0 in A[2:])for z in angles]

def projected(A,b,anchor=None):
    out=halves(A)
    cc=C(0);m0=C(0);m1=C(0);cf=C(0)
    for j,(v,p) in enumerate(A):
        u0=anchor[j] if anchor is not None else None
        f=half**(v+1)
        # J_0, J_1, J_2 each represent multiplication by an extra power of z or 1-z.
        vals=[C(0)]*3;fp=[C(0)]*3
        tt=p.coeffs()+[C(0),C(0)]
        for k in range(len(tt)):
            x=v+1+k
            c=f/x
            for r in range(3):
                vals[r]+=tt[k-r]*c
                if u0 is not None and u0+1+k==0:fp[r]-=tt[k-r]/x
            f*=half
        cc+=6*(vals[1]-vals[2])
        y=[a+q for a,q in zip(vals,fp)]
        cf+=6*(y[1]-y[2])
        if j<2:m0+=y[0]-y[1];m1+=y[1]
        else:m1+=y[0]-y[1];m0+=y[1]
    return out+[cc,m0,m1,cf]

if __name__=='__main__':
    ctx.prec=260
    for b,s in [(C('.018'),C(3.5,.5)),(C('.018','.012'),C('2.0381','.033'))]:
        N=86
        for i in range(3):
            t0=time.time()
            y=pieces(b,s,i,N)
            t1=time.time()
            v=projected(y,b,[None,-1,0,None])
            print(i,'timing',t1-t0,time.time()-t1,flush=True)
            x=angular(b,s+int(i==0),N)[i]*C('.25')**b
            r=sum((half**j)*p(half)for j,p in y[2:])
            print('differences L,R', (v[4]/x-1).str(6),(r/x-1).str(6),flush=True)

