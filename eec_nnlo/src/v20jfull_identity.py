"""A full-mass Ward identity testing the rectangle and its normalization.
Insert Q/Q into a factorized bubble with X=(-2,-1,-1,-1). The D23 numerator
is averaged directly in the two precision simplices, without energy IBP.
"""
from v20jfull_pack import *
def direct():
    D,E,order=scalar()
    K=Set(D)
    def mon(f):
        c,t=K.product([(f,1)])
        return Expr({t:Rat([c])})
    def corr(P):
        R={}
        for k,v in P.D.items():
            for h,w in E.items():
                # Remove the scalar gamma(5) and keep the Jacobian and sector factor.
                y=w//gamma(5)
                assert y*gamma(5)==w
                c=plus(h,k)
                R[c]=R.get(c,Poly())+y*Poly(v.coeffs())
        return R
    x,y,p,q,u,v,t,z,a,*_=ring().gens()
    R=1+z;A=a*R;T=1+p+q;U=1+u+v
    H=U+A*u+a*v
    invS=mon(A*T)/mon(A*T+p+R*q)
    x,p,q,u,v,z,a,X,R,A,T,U,H=map(mon,[x,p,q,u,v,z,a,1+x,R,A,T,U,H])
    xi=x/X;eta=X**-1
    x0=xi/T;y0=eta/U
    L=xi*p/T;M=eta*u/U;W=p/(T*A)
    P=xi*q/T;Q=eta*v/U;V=q/(T*a)
    r=L+M+W;s=P+Q+V
    det=xi*eta*H/U
    h=Rat([1,1]);tilt=Rat([2,-2])
    C=(L+M)*s-(P+Q)*r
    B=(L*eta-M*xi)*s-(P*eta-Q*xi)*r
    # Scalar has X=(0,0,-2,-2) after multiplying by S and cancelling it.
    # For D01=1 the inserted term has X=(-1,0,-1,-1).
    xy=r*s/x0*Rat(gamma(5).coeffs())
    # For D23 the inserted term has X=(-2,-1,0,0).
    z2=((C**2+W*s**2+V*r**2)*det*h+B**2*tilt)/(x0**2*y0)*Rat(gamma(4).coeffs())
    return D,corr((xy+z2)*invS),order
def prove(show=False):
    ctx.cap=15
    j=0;X=(-2,-1,-1,-1)
    bubble=exact_free((),[(j,X,(-1,-1,-1,-1,0),Q(1),0)])
    D,E,order=direct()
    if show:print('direct',len(E),order,flush=True)
    t=checked(D,E,order,show)
    terms={'bubble':bubble,'diagonal':t}
    for i,(l,r)in enumerate(ang[:4]):
        x=list(X);x[l]+=1;x[r]+=1
        d=[-1]*4+[0];d[i]=0
        p=tuple(q for q in P4 if q!=i)
        U=[(0,tuple(x),tuple(d),Q(1),0)]
        k=((15,),p,())
        w=triangle(k,0,U,show)
        terms[str(i)]=w['b']
    rhs=total(v for k,v in terms.items()if k!='bubble')
    checkeq({'b':bubble},{'b':rhs})
    return dict(powers='b=-epsilon through [b^1]',terms=terms,rhs=rhs,exact=True)
if __name__=='__main__':
    answer=prove(True)
    (results/'v20jfull_identity.json').write_text(json.dumps(answer,indent=1)+'\n',encoding='utf8')
    print('PASS',flush=True)
