"""Reduce the four-edge rectangle by its full-mass numerator identity."""
from v20jfull_ratio import *
from v20kq import expgen
P4=(0,1,2,3)
def cut(I,data):
    n=len(I)
    B=defaultdict(lambda:defaultdict(Q))
    def add(k,j,x,d,c):
        B[k][j,tuple(x),d]+=c
    def rec(k,j,x,t,c):
        if t==0 or k==0:
            add((k,P4),j,x,(-1,-1,-1,-1,t),c)
            return
        h=list(x);h[2]-=1;h[3]-=1
        rec(k-1,j,h,t-1,c)
        a=h.copy();a[0]+=1;a[1]+=1
        rec(k,j,a,t-1,-c)
        for i,(l,r)in enumerate(ang[:4]):
            a=h.copy();a[l]+=1;a[r]+=1
            d=[-1]*4+[t-1];d[i]=0
            p=tuple(q for q in P4 if q!=i)
            add((k,p),j,a,tuple(d),-c)
    for j,x,d,c,idx in data:
        assert d[:4]==(-1,)*4
        rec(n,j,x,d[4],c)
    return {a:[(j,x,d,q,idx)for(j,x,d),q in L.items()if q]for a,L in B.items()}

def residual(I,J,data):
    x,y,r,s,u,v,t,a,d,z,e,w=ring().gens()
    P=ring().constant(0)
    X=(x,y,r,s)
    for j,m,h,q,i in data:
        assert h==(-1,-1,-1,-1,0)
        assert min(m[0],m[1],m[2]+2,m[3]+2)>=-4
        P+=u**j*q*prod(t**(i+k)for t,i,k in zip(X,m,(4,4,6,6)))
    den=prod(X)**4
    # Symmetrise the detector labels and the unresolved labels independently.
    S=ring().constant(0);Z=ring().constant(1)
    for l in (0,1):
        for h in (0,1):
            perm=(l,1-l,2+h,3-h)
            G=ring().constant(0)
            for exp,q in P.terms():
                G+=u**exp[4]*q*prod(X[perm[i]]**exp[i]for i in range(4))
            H=prod((sum(X[perm[i]]for i in range(4)if m>>i&1)for m in J),start=ring().constant(1))
            S=S*H+Z*G;Z=Z*H
    P=S/(4*Z*den*sum(X))
    assert all(not any(g[i]for i in range(12)if i!=4)for g,c in P.terms())
    return Poly([P.to_dict().get((0,0,0,0,i,0,0,0,0,0,0,0),0)for i in range(12)])
def scalar(c=Poly([1]),show=False):
    # a2=c(1+z), a3=c. The exchanged sector has identical value.
    x,y,p,q,u,v,t,z,a,*_=ring().gens()
    R=1+z;A=a*R
    T=1+p+q;U=1+u+v
    S=A*T+p+R*q;H=U+A*u+a*v
    # X=x/(1+x), t2=p/T, t3=q/T, u2=u/U, u3=v/U
    # w_i=t_i/a_i. X Y survives the transfer Jacobian; S and H are numerators.
    # Weighted measure is X Y dX * dt2 dt3 (1-t2-t3)^2/(t2 t3)
    #   * du2 du3 (1-u2-u3)^2 * da2 da3 * (A*T/S)^4 * (U/H)^3.
    twist=[(x,4),(1+x,-8),(T,-2),(U,-2),(p,1),(q,1),(T,-2),(A,-1),(a,-1),
           (A*T,7),(S,-7),(H,2),(U,-2)]
    bare=[(x,1),(1+x,-4),(T,-3),(p,-1),(q,-1),(U,-5),(a,1),
          (A*T,4),(S,-4),(U,3),(H,-3)]
    B={}
    for f,n in twist:expand(B,f,identity(1),n)
    for f,n in bare:expand(B,f,sparse(1))
    for j in (0,2,3,4,5,7,8):expand(B,ring().gens()[j],sparse(1))
    D={f:exact(g)for f,g in B.items()}
    w,k=Set(D).product(bare)
    E={k:gamma(5)*c*2*w}
    order=(0,3,4,2,5,7,8)
    return D,E,order
if __name__=='__main__':
    ctx.cap=15
    for k in [((15,),P4,(5,)),((15,15),P4,())]:
        I,p,J=k;T=cut(I,cases(0)[k])
        for (n,q),data in T.items():
            print(k,n,q,len(data),Counter(d[4]for j,x,d,c,i in data),flush=True)
            if q==P4 and n:print('res',residual(I,J,data),flush=True)
    D,E,o=scalar()
    print(push(D,E,o,True))
