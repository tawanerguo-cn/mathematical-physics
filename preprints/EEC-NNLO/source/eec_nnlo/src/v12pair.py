"""Connected RR and RV poles in the v11 Sudakov box convention.
All series carry b^4, b=-epsilon. No input from VV for the construction."""
from v11inclusive import *
from v12gg import trees
from ibp_insertions import logz,beta
L,H,A,B=s.symbols('L H A B')
k=ratio((),1)
q,g,a=init()
dq=F*q
dg=C*g+f*a
def tr(t):
    t=s.expand(t)
    return sum(t.coeff(b,j)*b**j for j in range(4))
def prod(*xs):
    r=s.S.One
    for x in xs:r=tr(r*x)
    return r
def power(l):return 1+b*l+b**2*l**2/2+b**3*l**3/6
def conv(t):
    return s.expand(t.subs({e:-b,p:6*Z,u:V,n:2*f}))
def emit(t):
    return [s.factor((-1)**j*t.expand().coeff(b,j))for j in range(4)]
@lru_cache(None)
def pair(qq):
    X=power(L)
    if qq:
        h,rv,rr=antenna_qq()
        def color(t):return s.expand(s.cancel(conv(t)/(N-1/N))).xreplace({1/N:C-2*F,N:C})*2*F
        cc=F;d=dq
        R=F*tree()
        W=F*((2*F-C)*tree(1)+2*C*tree(0,1))
        dR=(2*dq+dg)*R
    else:
        h,rv,rr=antenna_gg()
        def color(t):return conv(t).xreplace({1/N:C-2*F,N:C})
        cc=C;d=dg
        G,D,Gx,Dx,Dy=trees()
        W=3*C*C*Gx+f*((2*F-C)*Dx+2*C*Dy)
        R=C*G+f*D
        dR=3*dg*C*G+(2*dq+dg)*f*D
    Q=conv(logz(2 if qq else 0,0 if qq else 2,0)[0])
    I=prod(k,2*cc*X+2*b*d)
    ins=prod(k,k,X,tr(X*tr(W))+b*tr(dR))
    vr=prod(X,b*b*(Q+color(h)))
    real=prod(X,X,b**4*color(rr))
    virt=prod(X,X,b**4*color(rv))+prod(beta*b/2,X,1-X,k,R)
    dr=tr(real-ins+prod(I,I)/2)
    dv=tr(virt+ins-prod(I,vr+I))
    return dr,dv
def assemble():
    qs=pair(True);gs=pair(False)
    def mix(i):
        q0,g0=qs[i],gs[i]
        dq=q0-q0.subs(L,0);dg=g0-g0.subs(L,0)
        def edge(r,t):return s.cancel(r.subs(L,t))
        return s.cancel(q0+g0.subs(L,0)/2+C/(4*F)*(edge(dq,A)+edge(dq,B)-2*edge(dq,H))+(edge(dg,A)+edge(dg,B))/4).subs(L,H).expand()
    return mix(0),mix(1)
def check():
    ell=(2*F-C)*H+C*(A+B)
    t=assemble()
    ll=conv(logz(2,1,ell)[1])*b**4
    print('sum',emit(sum(t)+ll))
    for qq in (True,False):
        print(qq)
        for x in pair(qq):
            print('const',emit(x.subs(L,0)))
            print('logs',emit(x-x.subs(L,0)))
    return t
def differential():
    lc=tr((1+2*b)**2*(2-2*Z*b*b+10*V*b**3)+(1+2*b)*b*((1+b)*geom(3)-4))
    jc=tr(2*(1+b)*(1+2*b)*b*geom(3))
    cp=prod(k,k,ratio((1,1),2)**2,geom(1)**2)
    X=power(L)
    sr=prod(cp,C*lc+2*f*jc,X**2-1)/8-prod(b,k,k,dg,X-1)
    sv=-prod(1-3*Z*b*b,C,X**2-1)/4+prod(b,k,beta/2+k*dg,X-1)
    terms=[]
    for cc,rc,entry in [(F,(F-C/2)*(-2*Z+s.Rational(5,4))+C*s.Rational(7,8),True),(C,C*(-Z+s.Rational(67,36))-13*f/18,False)]:
        dr,dv=pair(entry)
        j=2*b**3*rc*L
        assert not tr(dr-dr.subs(L,0)-2*cc*(sr-j))
        assert not tr(dv-dv.subs(L,0)-2*cc*(sv+j))
        terms.append(j/2)
    Jq,Jg=terms
    def weld(d,r):
        return tr(pair(True)[d].subs(L,0)+pair(False)[d].subs(L,0)/2+
                  (2*F-C)*(r+(-1)**(d+1)*2*Jq).subs(L,H)+
                  C*sum((r+(-1)**(d+1)*(Jq+Jg)).subs(L,u) for u in (A,B)))
    return weld(0,sr),weld(1,sv),sr,sv,Jq,Jg

def compute():
    dr,dv,sr,sv,jq,jg=differential()
    assert all(not s.expand(x-y) for x,y in zip((dr,dv),assemble()))
    ell=(2*F-C)*H+C*(A+B)
    v,ll=map(conv,logz(2,1,ell))
    I=prod(k,(2*F-C)*power(H)+C*(power(A)+power(B))+b*(2*dq+dg))
    hh=s.symbols('h0 h1 g0 g1')
    vh=F*(hh[0]-b*hh[1])+C*(hh[2]-b*hh[3])
    real=tr(dr-prod(I,I)/2)
    virt=tr(dv+prod(I,I+b*b*(v+vh)))
    vv=tr(b**4*(v*v/2+ll+v*vh))
    assert not tr(real+virt+vv)
    # Difference v10 extension + v11 H4 minus matched RR
    from v12gg import model_error
    from v11inclusive import main
    qe=[s.sympify(i) for i in main()['qq_model_minus_inclusive']]
    ge=model_error()
    delta=tr(sum((-b)**j*(F*x+y/2) for j,(x,y) in enumerate(zip(qe,ge)))+
             (2*F-C)*2*jq.subs(L,H)+C*sum((jq+jg).subs(L,u)for u in (A,B)))
    def rows(t):return [str(z) for z in emit(t)]
    out=dict(powers=list(range(-4,0)),scope='Born CDR. Per hard tree stripped of CF. L,H,A,B denote logs. Add I4R4 to RR and subtract it from RV.',
         qq=[rows(v) for v in pair(True)],gg=[rows(v) for v in pair(False)],
         soft_R=rows(sr),soft_V=rows(sv),q_shift=rows(jq),g_shift=rows(jg),
         connected_R=rows(dr),connected_V=rows(dv),RR_minus_I4=rows(real),RV_plus_I4=rows(virt),
         VV=rows(vv),model_minus_matched=rows(delta),sum=rows(real+virt+vv))
    return out
if __name__=='__main__':
    out=compute()
    print(out['model_minus_matched'],out['sum'])
    (root/'results/v12pair.json').write_text(json.dumps(out,indent=1)+'\n')
