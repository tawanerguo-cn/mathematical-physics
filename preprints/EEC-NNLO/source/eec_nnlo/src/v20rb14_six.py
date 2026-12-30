"""Opposite detector attached to the common spectator in 7,13 after 0<->1."""
from v20rb14_polar import *
from v20rv_fuchs import gauss

@cache
def shell6(i,r,s,t,d0):
    R=Ring.get(tuple('adzEywWULqOJ'))
    a,d,z,E,y,w,W,U,L0,q,O,J=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    B=1+w*(U+y)+W*z
    J0=J*(1-E)
    K=(w*a+W*d)*(L0+w*(U+y))+W*z*(A-x)+x*w*W*J*((U+a-d)*(U+y-z)*(1-E)-U*(U+y))
    if i<2:
        vec=[(1,0,1,1,0,q*(B if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J0),
             (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*J0)*(B-q+sgn*v*q*(U+y-z)*J0))]
    def cut(P):return R.from_dict({k:v for k,v in P.terms()if k[0]<=r and k[1]<=s and k[2]<=t and k[3]<=d0})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(r+s+t+d0+1):
            if not p:break
            for m,v in p.terms():
                ra,rd,rz,l,py,pw,pW,pU,pL,pq,b,c=map(int,m)
                if (ra,rd,rz)!=(r,s,t)or l>d0:continue
                f=v*(-1)**(n+r+s+t+l)*factorial(r)*factorial(s)*factorial(t)*factorial(d0)
                f/=factorial(n)*factorial(d0-l)
                out.append((j+n,al,ext,inv,hp,py,pw,pW,pU,pL,pq,l,d0+c-b,f))
            p=cut(p*K)
    return out

@cache
def terms6(e,m):
    assert e==(5,7,14,15,15)
    m=list(map(int,m))
    for u,v in [(1,4),(2,5),(3,6)]:m[u],m[v]=m[v],m[u]
    f=-m[0];j=1-m[4]
    r,s,t,d0=m[1],m[2],m[5],m[7]
    assert f+j+2-r-s-t-d0==1
    k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    out=defaultdict(Q)
    for p,al,ext,inv,hp,py,pw,pW,pU,pL,pq,l,H,fac in shell6(k,r,s,t,d0):
        v=fac*mult(j,py)
        if not v:continue
        J=j+py
        P=p-f-J
        n=1+pU
        wt=(P,P,n,pw-J-n,pW,H+P+J,J)
        power=(-f,pL+n-P,pq,al,ext,inv)
        out[wt,power,(hp,l,d0)]+=v
    return [(k,v)for k,v in out.items()if v]

def table6(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        for c,n,m,p,d in tr:
            for sig,w in terms6(e,m):out[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}

def tensor(G,H):
    def kron(a,b):
        return Mat([[u*v for u in r for v in s]for r in a.tolist()for s in b.tolist()])
    E=eye(2)
    return Sys(kron(G.A,E)+kron(E,H.A),kron(G.B,E)+kron(E,H.B),kron(G.v,H.v))

def basis6(h,key,N):
    # The first six rows use A-1. They generate both r^0 and r^1 via V_1.
    k,p,n,a,b,d0=key
    assert n==1
    K,P,n,A,Q,d=parameters(h,key)
    T=K+P;S=A+Q
    spec=k,p,1,a-1,b,d0
    F=fundamental(h,spec,N)
    E=eye(10)
    v=[Mat([q])for q in E.tolist()]
    R=face_seed(h,spec)
    phi=R*(v[0]+v[1]/T)
    up=-R*K*(v[0]+v[1])/T
    V=phi-d*v[3]-v[4]
    f0=((A-1)*v[3]-V)/(S-1)
    f1=(Q*v[3]+V)/(S-1)
    uf0=((A-1)*v[4]-(up-d*v[4]-v[5]))/(S-1)
    def residues(x):
        L=1-x
        H=Mat(10,10)
        for i in range(6):
            for j in range(6):H[i,j]=L*F.A[i,j]-x*F.B[i,j]
        rr0=-(K+x)*v[6]+x*d*v[6]+x*(Q+K-d)*v[8]-x*A*v[9]+K*f0+uf0
        rr1=(A-1+x*(d-1))*v[7]-Q*v[6]+x*(1-d)*v[9]
        dlphi=phi*H+x*(up+phi)
        b0=((A-1)*L*phi-dlphi)/(S-1)
        b1=(Q*L*phi+dlphi)/(S-1)
        for i,(f,r,bnd)in enumerate(((f0,rr0,b0),(f1,rr1,b1))):
            # J_{P-1}(d+1) = (J(d+1)-J(d)+F(d))/L.
            delta=v[i+8]-v[i+6]+f
            r2=r-f*H+(1-L*(d+1)-(P-1)-2*x)*delta+(P-1)*L*v[i+8]+bnd
            for j in range(10):
                H[i+6,j]=r[0,j];H[i+8,j]=r2[0,j]
        return H
    M0=residues(0);M1=-residues(1)
    I=eye(10);tot=Mat(10,1)
    for branch,sig in enumerate((C(0),A-1)):
        if branch:
            g=((-sig).gamma()*(P+sig).gamma()*P.rgamma()*(1+sig).gamma()
                *T.gamma()*(T+sig).rgamma()/B(A-1,Q))
        else:g=C(1)
        ph=R*g
        G=g*T/(T+sig)
        U0=-K*(1+sig)/(T+sig)*ph
        J=ph*gauss(K,1+sig,T+sig).beta(1,d+sig,N)
        U=ph-(d+sig)*J
        U2=U0-(d+sig)*U
        vals=[G,sig*G,sig**2*G,J,U,U2]
        for j in (0,1):
            if not branch:
                y=gauss(K+1,1,T+1).beta(1,d+j,N)/(T*B(h,h))
                vals.extend([y*B(A,Q),y*B(A-1,Q+1)])
            else:
                u=d+j+sig+P
                z=tensor(gauss(K,-sig,1),gauss(P,1,u).flip())
                y=z.beta(1,T,N)*B(sig+1,-sig)/((u-1)*B(h,h))
                vals.extend([C(0),y])
        col=Mat([[value]for value in vals])
        err=(M0-I*sig)*col
        assert max(abs(y)for y in err.entries())<R0('1e-21'),err.str(9)
        col*=half**sig
        tot+=col
        for i in range(1,2*N):
            col=(((i+sig)*I-M0).solve((((i-1+sig)*I-M0-M1)*col)/2)).mid()
            tot+=col
    return Sys(M0,M1,tot)

if __name__=='__main__':
    ctx.prec=450
    h=C('2.375')
    key=(0,0,1,-1,0,0)
    N=168
    F=basis6(h,key,N)
    print(F.v.str(15))
    T=table6(data_extra((384,)))
    print(len(T),[(min(z),max(z))for z in zip(*(q for q,t,w in T))],flush=True)

