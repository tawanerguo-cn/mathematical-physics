"""Physical RV + the v20angdirect I4' operator. All series use b=-epsilon.
Local projectors: Sudakov box, s_ab/[x(1-x)] < 1, u,r < 1 on the overlap.
All polynomials have a factor b^4 absorbed and strip F times the Born T3.
"""
from v20angdirect import (s,b,F,N,f,H,A,B,Z,V,T,root,json,gamma,CDR,truncate,
                         mul,split,invert,powx,rr3,lru_cache)
from v19jets import B0
import ibp_insertions as ir
colors=(F**2,F*N,N**2,F*f,N*f,f**2)
names=('FFF','FFA','FAA','FFf','FAf','Fff')
hf,ha,hf1,ha1,hf2,ha2=s.symbols('hF hA hF1 hA1 hF2 hA2')
def coeff(t):
    p=s.Poly(t,F,N,f)
    row=[s.factor(p.coeff_monomial(c)) for c in colors]
    assert s.expand(t-sum(x*c for x,c in zip(row,colors)))==0
    return row
def rows(t):
    return [coeff(t.coeff(b,j)) for j in range(5)]
def linv(n,m):
    return invert(1+s.Rational(m,n)*b)/n
@lru_cache(None)
def moments():
    # I_n=b int X^(3b-1) x^n D(x) dx, D(x)=1-F(1,b;1+b;1-1/x)
    # J_n=b int X^(3b-1) x^n dx
    J=[2*B0(3,3)/3]
    G=1+s.Rational(3,7)*b**2*(Z-4*b*V+s.Rational(115,4)*b**2*T)
    I=[truncate(J[0]-mul(s.Rational(7,12),B0(4,3),G))]
    for n in range(4):
        factor=linv(n,6) if n else None
        J.append(mul(n+3*b,factor,J[n]) if n else J[n]/2)
        I.append(mul((n+4*b)*I[n]-b*(J[n]-J[n+1]),factor) if n else truncate((4*I[n]-J[n]/2)/6))
    x=s.Symbol('x')
    y=1-x;X=x*y
    def wt(poly,mom):
        return truncate(sum(z*mom[j] for (j,),z in s.Poly(poly,x).terms()))
    def test(q):
        return wt(q,J),wt(q,I),wt(q.subs(x,y),I)
    scaled=[x*(1+x*x+b*y*y),1-2*X+X**2,X-2*X**2*linv(1,1)]
    (q,qx,qy),(g,gx,gy),(p,px,py)=map(test,scaled)
    assert not any(s.expand(z-y)for z,y in zip([q,g,p],split(3,3)))
    assert gx==gy and px==py
    n_q=mul(b**2,linv(1,2),wt(X*(1+b*y),J))
    n_g=mul(b**2,linv(1,2),linv(1,1)**2,linv(3,2),wt(X*(1+2*b*X),J))/2
    t=mul(linv(1,2),b*(3*F-beta)+b**2*(N-2*F+(N+4*f)*linv(3,2)/3))
    q1=truncate(F*(-N*q+N*qy+(2*F-N)*qx+(N-F)*n_q))
    g1=truncate(N*(N*(-g+2*gx)+(N*(1+b)-2*f)*n_g))
    p1=truncate(f*((N-2*F)*p+2*N*px+mul(t,p)))
    return I,J,q1,g1,p1

beta=(11*N-4*f)/3
S=2*F+N
def rho(j):return (2*F-N)*H**j+N*(A**j+B**j)
def sigma(j):return (3*N/4+beta/4)*(A**j+B**j)+3*(2*F-N)*H**j/2
def edge(j):return (2*F-N)*powx(j*H)+N*(powx(j*A)+powx(j*B))
L=rho(1)
J=L-3*F-beta/2
Q=-S-b*J
h0=F*hf+N*ha
h1=F*hf1+N*ha1
h2=F*hf2+N*ha2
vv1=Q+b*b*(h0+b*h1+b*b*h2)
def convert(t):
    return t.xreplace({ir.C:N,ir.F:F,ir.f:f,ir.e:-b,ir.u:V,ir.p:6*Z})
@lru_cache(None)
def virtual():
    k=CDR()[0];g=gamma(1)
    U=edge(1);U2=edge(2)
    Vq=2*(2*F-N)*powx(H)+N*(powx(A)+powx(B))
    Vg=N*(powx(A)+powx(B))
    q,z,p=split(2,2)
    qx,zx,px=split(3,2);qy=split(2,3)[0]
    qt,zt,pt=split(3,3)
    _,_,q1,z1,p1=moments()
    G=2*F*q+N*z
    dQ=F*(q-gamma(2));dA=N*(z-gamma(2))+f*p
    DG=2*dQ+2*dA;DE=4*dQ
    # Time-like interference and soft ratio
    R=mul(g,gamma(-1))
    lam=mul(g**2,gamma(-1),invert(gamma(2)),1-3*Z*b**2+s.Rational(15,4)*T*b**4)
    wG=vv1+b*beta/2+mul(k,DG)+mul(g,U)
    wD=vv1+b*beta/2+mul(k,DE)+mul(g,U)
    soft=mul(k,wG,U)-mul(k,N,lam,R,U2)/4
    tagged=mul(Vq,F*(qx-q)+N*(qy-qx)/2)+mul(Vg,N*(zx-z)+f*(px-p))
    internal=2*F*N*qt+N*N*zt+(2*F-N)*f*pt
    col=(mul(k,wG,G)+mul(k,wD,f*p)+tagged+internal/2+mul(k,lam,2*q1+z1+p1)/2)
    overlap=mul(k,S,wG)+N*(S-U)/3-mul(k,S,N,lam,R)/4
    total=truncate(soft+col-overlap)
    return dict(soft=truncate(soft),collinear=truncate(col),overlap=truncate(overlap),rv3=total,
        loop_q=q1,loop_g=z1,loop_f=p1)
def vv():
    Q0,L2=map(convert,ir.logz(2,1,ir.ell))
    Q0=Q0.subs(ir.ell,L)
    L2=L2.subs(ir.ell,L)
    assert s.expand(Q0*b**2-Q)==0
    D0=-rho(2)/2+sigma(1)+7*Z*S/2
    D1=rho(3)/6-sigma(2)/2-7*Z*J/2+V*S/3
    K=convert(ir.K)
    X0=beta*D1/2+K*D0+3*Z*(beta*J/4-K*S/4)/2-7*V*beta*S/24
    return truncate(Q*Q/2+b**4*L2+Q*(vv1-Q)+b**4*(D0*h0+X0-D0**2/2))
def compute():
    import time
    start=time.perf_counter()
    out=virtual().copy()
    out.update(vv=vv(),rr3=rr3())
    t=truncate(out['rv3']+out['rr3']+out['vv'])
    for i in range(4):
        print('residual',i-4,coeff(t.coeff(b,i)),flush=True)
    assert not any(t.coeff(b,i) for i in range(4))
    assert not t.has(hf1,ha1,hf2,ha2)
    out['sum_no_catani']=t
    print('sum',coeff(t.coeff(b,4)),flush=True)
    out={k:rows(t) for k,t in out.items()}
    print(time.perf_counter()-start,flush=True)
    return dict(scope="CDR Born b=-eps, hard F T3 and phase space stripped. Add Catani finite qqg separately. RV includes UV and I4'.",
                colors=names,powers=list(range(-4,1)),terms=out)
if __name__=='__main__':
    (root/'results/v20virt.json').write_text(json.dumps(compute(),indent=1,default=str)+'\n',encoding='utf-8')
