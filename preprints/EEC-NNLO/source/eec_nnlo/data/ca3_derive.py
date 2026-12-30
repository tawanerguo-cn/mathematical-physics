"""Exact PP, PS, SS reductions of the transverse fermion-loop vertex.
Run with PYTHONPATH=src. Formula derivation only. No input quadratures.
The local Hermite routine follows data/nlo_ss_derive.py.
"""

def primary():
    import sympy as s
    x,z,r,t=s.symbols('x z r t')
    v=1-x; u=1-z*x; y=v*(1-t)/u
    U=1-y; V=v; f=t*V
    B=U-f; H=V-f
    K=2*B*H+(B+H)*f
    A=B*(U*f-2*V)
    D=H*(V*f-2*U)
    C=-B*U*f-4*B*H-2*B*f-H*V*f-2*H*f
    R=(U*V-f)/(B*H)
    J=x*x*y*y/(2*u)
    W=(A+D)*(1-2*R)+C
    rational = s.cancel(J*W/(6*U*V*f*t))
    logs = s.cancel(J*K/(3*U*V*f*t))
    T=1-z
    a=T*x/v; b=T/(z*v); q=1/b
    def residue(P,r):
     return s.factor(s.cancel(P*(t+r)).subs(t,-r))
    ra=residue(rational,a)
    rb=residue(rational,b)
    la=residue(logs,a)
    l2=s.factor(s.cancel(logs*t*t).subs(t,0))
    r0=residue(rational,0)
    l1=residue(logs-l2/t**2,0)
    R=s.Poly(s.cancel(rational-ra/(t+a)-rb/(t+b)-r0/t),t)
    G=s.Poly(s.cancel(logs-la/(t+a)-l2/t**2-l1/t),t)
    assert R.degree()==G.degree()==1
    Y0=v/u
    assert s.cancel(r0+q*l2 + x*x*Y0*Y0*(x*x+Y0*Y0)/(6*u*(1-Y0)*v))==0
    H,X,Y,N,D,d1,d2=s.symbols('H X Y N D d1 d2')
    Q=H-N
    I0=(1+b)*Q-1
    I1=((1-b*b)*Q+b-s.Rational(1,2))/2
    ans=ra*(Q-X)+rb*Q+R.nth(0)+R.nth(1)/2+(r0+q*l2)*Y+la*(Q*Q/2-H*X+D-d1)+l1*(d2+Q*Q/2)+l2*(-Q+q-q*Q)+G.nth(0)*I0+G.nth(1)*I1
    w=s.symbols('w')
    integrand={}
    for p,c in s.Poly(ans,H,X,Y,d1,d2,domain="EX").terms():
     key=s.prod(r**k for r,k in zip([H,X,Y,d1,d2],p))
     expr=s.factor(c.subs(x,(1-w)/z)/z)

     integrand[key]=expr
    S=s.symbols("S")
    def laurent(p):
     top,bot=s.fraction(s.cancel(p))
     poly=s.Poly(bot,w)
     assert len(poly.terms())==1
     for (n,),c in s.Poly(top,w).terms():
      yield n-poly.degree(), s.factor(c/poly.LC())
    def mom(n,key):
     m=s.Integer(n+1)
     if m==0:
      return {1:-N,H:-N*N/2,H**2:-N**3/3,X:-D,Y:-D-N*N/2,H*X:S,d1:-D*N-2*S,d2:-D*N-2*S}[key]
     if key==1:return (1-T**m)/m
     if key in (H,H**2):return (-T**m*N**(1 if key==H else 2)-(1 if key==H else 2)*mom(n,key/H))/m
     def diff(i,a,key=1):
      return sum(c*mom(n,key) for n,c in laurent((w**i-a**i)/(w-a)))
     if key==X:return -diff(m,1)/m
     if key==Y:return -diff(m,T)/m
     if key==H*X:return (-diff(m,1,H)-mom(n,X)-D)/m
     if key==d1:return (-T**m*D+diff(m,1,H)+D)/m
     if key==d2:return (D-T*(diff(n,T,H)-N*diff(n,T)+T**n*(D+N**2/2)))/m
     raise KeyError
    out=0
    for key,expr in integrand.items():
     p=s.factor(s.cancel(expr*(w-T)).subs(w,T))
     if p!=0:
      assert key in (1,H)
      out+= p*(D+N*N/2) if key==H else 0
      assert s.cancel(p-(-5 if key==H else 5*N)/(12*z*z*(z-1)))==0
      expr=s.cancel(expr-p/(w-T))
     for n,c in laurent(expr):out+=c*mom(n,key)
    print('pp',s.factor(out))


def secondary():
    import sympy as s
    x,y,z,r,L,h,Y,Z,P,N=s.symbols("x y z r L h Y Z P N")
    # Y=ln y, Z=ln z, P=ln(1-y), N=ln(1-z), h=ln A
    u=s.symbols('u')
    A=1-z*y
    K=(1-y)/A
    B=(1-z)*y
    d0=K*(P-h-1)
    d1=K**2*(P-h-s.Rational(1,2))/2
    d2=(A*h-B*(N+Y))/A-K
    T=z*(1-y)*(d1+K**2*(2*h-Z-Y-2*P)/2)+(2-z*y)*(2*d2-d0-K*(2*h+Z+Y)) -(2-z*y)*(K*(Y+N-2*h)-d0)+z*(K**2*(Y+N-2*h)/2-d1)
    coef=s.collect(s.apart(T.subs(y,(1-u)/z),u),u,evaluate=False)
    for k,v in coef.items():print(k,s.collect(s.expand(v),[h,Z,Y,P,N]))
    print('Q integral')
    delta=(1-r*r)/4
    k=2/(1+r)
    poly=s.Poly(s.cancel(r*delta*k**4-2*L*(delta*k**4/4-4*delta*k**3/3+k**2)),L)
    sp=s
    def hermite(R):
        """R(r)=D_op f + a + b/(r+1) + m/(r-1), D_op f=(r^2+z-1)f'+rf."""
        part=sp.apart(sp.cancel(R),r)
        f=sp.S.Zero
        for h in [0,-1,1]:
            for j in [3,2,1]:
                c=part.expand().coeff(r,-j-1) if h==0 else part.coeff((r-h)**(-j-1))
                d=sp.factor(-c/(j*(h*h+z-1)))
                term=d/(r-h)**j
                f+=term
                part=sp.apart(sp.cancel(part-((r*r+z-1)*sp.diff(term,r)+r*term)),r)
        b=sp.factor(((r+1)*part).cancel().subs(r,-1))
        m=sp.factor(((r-1)*part).cancel().subs(r,1))
        a=sp.factor(part-b/(r+1)-m/(r-1))
        assert not a.has(r)
        assert sp.cancel(R-(r*r+z-1)*sp.diff(f,r)-r*f-a-b/(r+1)-m/(r-1))==0
        return f,a,b,m


    def pack(y):
        n,d=sp.fraction(sp.cancel(y))
        ds=sp.Poly(d,z).terms()
        assert len(ds)==1
        return [[int(a) for a in sp.Poly(n,z).all_coeffs()],int(ds[0][1]),ds[0][0][0]]


    def reduce(poly):
        out=[]
        carry=sp.S.Zero
        boundary=sp.S.Zero
        for j in range(poly.degree(),-1,-1):
            f,a,b,m=hermite(poly.nth(j)+carry)
            assert sp.cancel(m-(j+1)*z*boundary)==0
            boundary=sp.factor(f.subs(r,1))
            print(j," f1 =",boundary," a =",a," b =",b," m =",m)
            out.append([pack(v) for v in [boundary,a,b,m]])
            carry=-j*(r*r-1+z)*f*2/(1-r*r)
        return out[::-1]


    out=reduce(poly)
    q,l,F,G,D=s.symbols('q l F G D')
    J0=s.symbols('J0')
    total=0
    for j,row in enumerate(out):
     f,a,b=[s.Poly(c,z).as_expr()/(d*z**n) for c,d,n in row[:3]]
     total+=f*[1,N/2-Z][j]+a*[J0,G-Z*J0][j]/q+b*[-N/2,D+Z*N/2][j]/z
    print('Q',s.factor(total))
    p0=1-z
    I={
    1:(1-z/2,-1+z/4,-1+3*z/4,-(1-p0**2+2*N*p0**2)/(4*z)),
    0:(1,-1,-1,(-z-p0*N)/z),
    -1:(-N/z,-D/z,-(D+N*N/2)/z,-N*N/(2*z)),
    -2:(1/p0,N/z,N/(z*p0),(N+z)/(z*p0))}
    ti=0
    for k,v in coef.items():
     p=k.as_powers_dict().get(u,0)
     c0,cy,cp,ch=I[p]
     v=v.expand()
     ti+=c0*v.subs({Y:0,P:0,h:0})+cy*v.coeff(Y)+cp*v.coeff(P)+ch*v.coeff(h)
    print('ti',s.factor(ti))
    ss=s.collect(s.expand((total+2*ti)/(12*z*z)),[D,Z,N],evaluate=False)
    print('ss',{k:s.factor(v) for k,v in ss.items()})
    print('ss factor',s.factor((total+2*ti)/(12*z*z)))


def mixed():
    import sympy as s
    a,b,c,d,h,f,U,V,m,g,x,y,Z=s.symbols("a b c d h f U V m g x y Z")
    B,H,et=s.symbols('B H et')
    K=2*B*H+(B+H)*f
    A=B*(B*f-2*H+f*f-2*f)
    D=H*(H*f-2*B+f*f-2*f)
    C=-B**2*f-4*B*H-B*f**2-2*B*f-H**2*f-H*f**2-2*H*f
    R=1-(1-B-H-f)*f/(B*H)
    N=s.cancel(B*H*((b/B-R)*(A*b/B+K)+h/H*(C*b/B+K-D*R)+D*h*h/H**2))
    N=s.expand(N.subs({B:U-f,H:V-f}))
    expr=N/(b*h*U*V)
    from ca3_trace import numerator
    assert s.cancel(numerator().subs({a:1-U-V+f,c:U-b-f,d:V-h-f})-N)==0
    # adjacent: b fixed, h fixed; x,y=x1,x3
    ps=expr.subs({V:1-x,b:g,h:1-x-y+g})
    # non-adjacent: c fixed, d fixed; x,y=x1,x4
    pn=expr.subs({V:1-x,b:U-g-f,h:y-g-f})
    # SS
    ss=expr.subs({f:g,V:x+y-U,h:b+y-U})

    L=x+y
    u0=g*(1-y)/(x-g)
    u1=L-g*(1-x)/(y-g)
    Pb=g*(1-y)/(y*U)+(2-g/x)/(L-U)-(2-g*L/(x*y))/(y-U)
    Ph=g*(1-x)/(x*(L-U))+(2-g/y)/U+(2-g*L/(x*y))/(y-U)
    Q=4*g-(g*L-4*g+2*L)*(1/U+1/(L-U))
    assert s.cancel(ss-Q-(x-g)*(U-u0)*Pb/b-(y-g)*(u1-U)*Ph/(b+y-U))==0

    t,l,w,z=s.symbols('t l w z')
    V=1-x
    n=y-g
    m=V-n; A=x-g
    p=g*V/n; L=x+y
    u=p+(L-2*p)*t
    q=(u*u-4*g*m/n*(x-p)*t*(1-t))

    def coef(P,a):return s.cancel(P*(U-a)).subs(U,a)
    R1=coef(ps,0);R2=coef(pn,0)
    S=coef(pn,g+f)
    ca=s.cancel(ps-R1/U);cb=s.cancel(pn-R2/U-S/(U-g-f))
    cc=s.factor(S/(f*(x-g)-g*m))
    cs=n*cc.subs(f,t*n)/t**2
    cr=s.cancel((ca+cb).subs({f:t*n,U:u})/t**2)
    cq=s.cancel((R1+R2).subs({f:t*n,U:u})/t**2)

    a=p; b=L-p; B=2*g-p*L; C=L*L-4*g; r=g/n;c=r*(1-y)
    eta=g*m/(n*A)
    T=(1+r)*(a*c+c*c+(B-r*C)*r)/(r*(b*c+c*c+(B-r*C)*(1+r)))
    def pf(P):
     p2=s.factor(s.cancel(P*t*t).subs(t,0))
     p1=s.factor(s.cancel((P-p2/t**2)*t).subs(t,0))
     pp=s.factor(s.cancel((t-1)*P).subs(t,1))
     pr=s.factor(s.cancel((t+r)*P).subs(t,-r))
     p0=s.factor(P-p2/t**2-p1/t-pp/(t-1)-pr/(t+r))
     return p2,p1,pp,pr,p0
    r2,r1,rp,rr,r0=pf(cr)
    s2,s1,sp,sr,ss=pf(cs)
    q2,q1,qp,qr,q0=pf(cq)
    assert s.cancel(q2/a+r2-s2)==0
    assert s.cancel(qp/b+rp+sp)==0
    assert ss==rr==0
    pole=s.factor(r1-s1+q1/a-q2*B/a**3)
    ans0=s.factor(-r2+s2*(2/eta-1)-q2*(b-B/a)/a**2+r0)
    sq=s.factor(q1/a-q2*B/a**3)
    factor=x*x*y*y/(12*n*n)

    assert s.cancel(T-1/y)==0
    assert s.cancel(q - a*a-2*B*t-C*t*t)==0
    assert s.cancel(qr/c-sr)==0
    assert s.cancel(q0 + (2-L)*n*n/(g*m)-n*n*(L+2)/g)==0
    tg=[r2,r1,rp,rr,r0,s2,s1,sp,sr,ss,q2,q1,qp,qr,q0]
    import json
    from pathlib import Path
    cols=json.loads(Path(__file__).with_name("ca3_poles.json").read_text())
    assert all(s.cancel(s.sympify(orig)-new)==0 for orig,new in zip(cols,tg))
    u=1-z*x; Y=(1-x)/u
    Aqg=x*x*Y*Y*(x*x+(2-x-Y)**2)/(2*u*(z*x*Y)*(1-x))
    assert s.cancel(s.integrate((factor*pole).subs(g,z*x*y),(y,0,Y))+Aqg/3)==0
    print("PASS poles, angular decompositions and PS IR residue")

    X,Y,Z,U,W,E,D,I,J,F=s.symbols('X Y Z U W E D I J F')
    # X log x, Y log y, Z log z, U log u, W log V, E log U, D log(1-y), I log m, J log(y+x*tau/u), F log tau
    nlog=Y+U
    mlog=I
    lloga=Z+X-Y-2*U+2*W
    llogb=2*J-Z-X-Y
    llogeta=Z+I-U-E
    llogetac=F-U-E
    llogsc=X+2*E-Z-Y-2*D
    G=[
    (ans0,1),
    (pole,nlog),
    (-2*s1,llogeta),
    (-2*sp,llogetac),
    (sr,llogsc),
    (-qp/b,llogb),
    (sq+n*n/(g*m),lloga)]
    reg={}
    for coef,logs in G:
     expr=s.factor((coef*factor).subs(g,z*x*y))
     P=s.Poly(expr,y)
     for (k,),cf in P.terms():
      reg[k]=reg.get(k,0)+cf*logs
    u=1-z*x; V=1-x; tau=1-z; ymax=V/u
    Z2,Li=s.symbols('Z2 Li')
    out= -x*ymax**2/(6*z*V)*(Z2-1)
    for k,cf in reg.items():
     p=k+1
     def moment(root,lo,hi):
      return hi - (root/ymax)**p*(hi-lo)-sum((root/ymax)**i/s.Integer(p-i) for i in range(p))
     ev={Y:W-U-s.Rational(1,p), E:moment(1/z,0,F-U),D:moment(1,0,X+F-U),I:W-s.harmonic(p),J:moment(-x*tau/u,X+F-U,0)}
     out+=cf.subs(ev)*ymax**p/p
    def linear(expr,key):
     return expr.diff(key) if key!=1 else expr.subs({k:0 for k in (Z,U,W,X,F,Z2)})
    # integrate x using w=1-zx
    w=s.symbols('w')
    def laurent(p):
     top,bot=s.fraction(s.cancel(p))
     poly=s.Poly(bot,w)
     assert len(poly.terms())==1, s.factor(bot)
     for (n,),c in s.Poly(top,w).terms():
      yield n-poly.degree(), s.factor(c/poly.LC())
    def mom(n,key):
     m=s.Integer(n+1)
     if m==0:
      return {1:-F,U:-F*F/2,X:-Li,W:-Li-F*F/2}[key]
     if key==1:return (1-tau**m)/m
     if key==U:return (-tau**m*F-mom(n,1))/m
     def diff(i,a,key=1):
      return sum(c*mom(n,key) for n,c in laurent((w**i-a**i)/(w-a)))
     if key==X:return -diff(m,1)/m
     if key==W:return -diff(m,tau)/m
     raise KeyError
    fin=0
    for key in (1,Z,U,W,X,F,Z2):
     val=s.factor(linear(out,key).subs(x,(1-w)/z)/z)
     for n,c in laurent(val):
      fin+=c*(key*mom(n,1) if key in (Z,F,Z2) else mom(n,key))
    print('regular',s.factor(fin))
    print({s.prod(u**v for u,v in zip([Z,F,Li,Z2],idx)):s.factor(c) for idx,c in s.Poly(s.cancel(fin),Z,F,Li,Z2).terms()})


def radial():
    import sympy as s
    w,t,r,z,L,N,D=s.symbols("w t r z L N D")
    p=t**3
    P=s.apart(p*((1+w)-2*w/(1-w*t))/(1-w),t)
    Q=s.apart(-2*p/((1-t)*(1-w*t)),t)
    def poly(i):
     c=s.cancel(i*(1-w*t)).subs(t,1/w)
     d=s.cancel(i*(1-t)).subs(t,1)
     return c,d,s.Poly(s.cancel(i-c/(1-w*t)-d/(1-t)),t)
    c,d,A=poly(P)
    e,f,B=poly(Q)
    print(c,d,A,e,f,B)
    ans=(1+w)**2*w*(sum(A.nth(k)*L/(k+1)-B.nth(k)/(k+1)**2 for k in range(6))-c*L*N/w-e*D/w-f*s.symbols('Z2'))

    # D-L*N -> Dbar. After this replacement set N=0 and D=Dbar.
    Z2=s.symbols('Z2')
    Rf=s.cancel(ans.subs(N,0)*(1-w)/(1+w))
    ar=-5*w*w/2-2*w+s.Rational(5,2)+2/w+2*Z2*(w*w+w)
    br=w**3/4+7*w*w/6+23*w/12+3+2/w
    cr=-2/w-2/w**2
    assert s.cancel(Rf-ar-br*L-cr*D)==0
    print("PASS PS radial rows in ca3_gpl.py")

if __name__ == "__main__":
    primary()
    secondary()
    mixed()
    radial()
