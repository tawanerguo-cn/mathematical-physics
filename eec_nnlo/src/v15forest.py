"""Integrated double projection minus nested single, from 1->3 traces and eikonals.
The input formula does not use two-leg inclusive rates. b=-epsilon.
Coefficients stored after multiplication by b^4, hard T3 (incl F) stripped."""
from v11inclusive import b,Z,V,T,s,root,json,F,C,f,ratio,reg,geom,init,lru_cache
H,A,B=s.symbols('H A B')
colors=[F*F,F*C,C*C,F*f,C*f,f*f]
names=['FFF','FFA','FAA','FFf','FAf','Fff']
def tr(x):
    y=s.expand(x)
    return sum(y.coeff(b,i)*b**i for i in range(5)).subs(Z**2,5*T/2).expand()
def mul(*xs):
    y=s.S.One
    for x in xs:y=tr(y*x)
    return y
def powx(l):return sum((l*b)**i/s.factorial(i) for i in range(5))
def mom(i,j,m,n):
    return tr(ratio((m,n),m+n)*reg(i,m)*reg(j,n)*s.series(1/s.prod(k+(m+n)*b for k in range(1,i+j)),b,0,5).removeO())
def marked():
    Y=ratio((2,1),3)
    def qu(i,j):
        return tr(2*(Y-1)/(j*b)-2*mom(1,1,i,j)+(1+b)*mom(1,2,i,j))
    d=tr(3*(Y-1)/(2*b)-2*mom(1,1,2,1)+mom(2,2,2,1))
    v=tr(mom(1,1,2,1)-2*mom(2,2,2,1)*sum((-b)**j for j in range(4)))
    return qu(2,1),qu(1,2),d,v
def edges(l):
    return (2*F-C)*powx(l*H)+C*(powx(l*A)+powx(l*B))
def triple():
    vals=json.loads((root/'results/v10exact.json').read_text())['kernels']
    return s.expand(sum((2 if name[-1]=='Q' else 1)*colors[names.index(name[:3])]*sum(s.sympify(z)*(-b)**j for j,z in enumerate(row['exact'])) for name,row in vals.items()))
def split():
    q,g,p=init();r,t,d,v=marked()
    k=tr(ratio((),1)**2);Y=ratio((1,1),2);R=1+Z*b*b+7*T*b**4/4
    U=edges(1);dg=C*g+f*p;D=2*F*q+dg
    E=(2*(2*F-C)*powx(H)+C*(powx(A)+powx(B)))*(F*(r-q)+C*(t-r)/2)+C*(powx(A)+powx(B))*(C*(d-g)+f*(v-p))
    J=C*F*q+(C*C*g+(2*F-C)*f*p)/2
    e_f=1-sum((-b)**i for i in range(4))/3
    Je=C*F*(b-3)/2+(-s.Rational(11,6)*C*C+(2*F-C)*f*e_f)/2
    # normalized moments are taken before restoring the coupling k^2
    return dict(mark=mul(-b,k,E),inner=mul(b,k,mul(Y,R,Je)-J),
                simplex=mul(2*(2*F**2+C**2),k,Y,Y-1))
@lru_cache(None)
def forest():
    q,g,p=init();r,t,d,v=marked()
    K=tr(ratio((),1)**2);Y=ratio((1,1),2)
    U=edges(1);dg=C*g+f*p;D=2*F*q+dg
    # connected double soft per edge, b^4
    L=tr(2*(1+2*b)**2*(1-Z*b*b+5*V*b**3-31*T*b**4/2)+(1+2*b)*b*((1+b)*geom(3)-4))
    J=tr(2*(1+b)*(1+2*b)*b*geom(3))
    corr=mul(K,Y,Y,geom(1),geom(1),C*L+2*f*J)/8
    cone=tr(mul(2,K,Y,2*F**2+C**2)+corr*(4*F+2*C)+mul(2*b,K,Y,2*F**2*q+C*dg))
    tc=tr(triple()-cone)
    soft=tr(mul(K,U,U)/2+mul(corr,edges(2)))
    mixed=mul(b,K,U,D)
    distinct=mul(b*b,K,F*q,F*q+2*dg)
    # v11 nested insertion, terms organized by mapped 4-parton soft or collinear
    outer=mul(K,U,U+b*(2*F*q+2*dg))
    internal=C*F*q+(C*C*g+(2*F-C)*f*p)/2
    quark=(F-C/2)*r+C*t/2
    gluon=C*d+f*v
    external=(2*F-C)*powx(H)*(2*quark+dg)+C*(powx(A)+powx(B))*(quark+gluon+F*q)
    regular=tr((2*F*q+2*dg)*(2*F*q+C*g)+4*F*q*f*p)
    coll=mul(b,K,internal+external+b*regular)
    RR=tr(tc+soft+mixed+distinct)
    bare=tr(RR-outer-coll)
    square=mul(K,U+b*D,U+b*D)/2
    return dict(triple_after_cone=tc,double_soft=soft,mixed=mixed,disjoint=distinct,
                S1_outer_soft=outer,S1_outer_collinear=coll,RR_double=RR,RR_minus_I4=bare,
                half_I2=square,connected=tr(bare+square))
def table(expr):
    c=s.Poly(expr,F,C,f)
    assert set(c.monoms())<=set(s.Poly(sum(colors),F,C,f).monoms())
    return [[str(s.factor(c.coeff_monomial(z).coeff(b,i)*(-1)**i)) for i in range(5)] for z in colors]
def run():
    r=forest()
    new=split()
    # Only validation below reads the independent rate route
    check=json.loads((root/'results/v12pair.json').read_text())
    for key,val in [('connected_R',r['connected']),('RR_minus_I4',r['RR_minus_I4']),('model_minus_matched',-sum(new.values()))]:
        diff=[s.expand((-1)**j*val.coeff(b,j)-s.sympify(x)) for j,x in enumerate(check[key])]
        print(key,diff,flush=True)
        assert not any(diff)
    assert all(not s.Poly(v,F,C,f).coeff_monomial(f*f) for k,v in r.items() if k not in ['connected','half_I2'])
    return dict(scope='Integrated projection. b=-eps; per hard T stripped, F already in color labels. Finite extension, not physical C.',colors=names,powers=list(range(-4,1)),blocks={k:table(v) for k,v in r.items()},change_vs_v10={k:table(v)for k,v in new.items()},v12_symbolic=True)
if __name__=='__main__':
    (root/'results/v15forest.json').write_text(json.dumps(run(),indent=1)+'\n')
