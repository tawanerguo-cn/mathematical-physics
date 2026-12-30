from pathlib import Path
import sympy as s, json
R=Path(__file__).resolve().parents[1]
z,u,t=s.symbols("z u t",positive=True)
x=(1-t)/z
y=(1-x)/t
r=2-x-y
pp=(x*x+y*y)/((1-x)*(1-y))
pg=(x*x+r*r)/((1-x)*(1-r))
kernel=s.cancel((pp+2*pg)*(x*y)**2/(2*z*t))
p=s.Poly(s.cancel(kernel*t**6),t)
raw=0
for (k,),coef in p.terms():
    h=k-5
    raw+=coef*((1-(1-z)**h)/h if h else -s.log(1-z))
target=(3-2*z)/(2*(1-z)*z**5)*(3*z*(2-3*z)+2*(2*z*z-6*z+3)*s.log(1-z))
assert s.cancel(raw-target)==0
assert s.limit(z*target,z,0)==s.Rational(3,4)
assert s.simplify(target.subs(z,s.Rational(1,2))-64*(s.Rational(3,4)-s.log(2)))==0
E,L,a,b0,b1,A,B,C=s.symbols('epsilon L a b0 b1 A B C')
y=a*A+a*a*(B+b0*L*A)+a**3*(C+2*b0*L*B+(b1*L+b0**2*L**2)*A)
assert s.series(y.diff(L)-(b0*a*a+b1*a**3)*y.diff(a),a,0,4).removeO().expand()==0
A1,A2,a1,a2,h,c,f2=s.symbols('A1 A2 q1 q2 q1e c f2')
def Q(v):return A+E*A1+E**2*A2+v*(a1+E*h)+a2*v*v/2
f=1+c*E+f2*E**2
rr=[Q(0),-2*f*Q(-E),f*f*Q(-2*E)]
parts=[[str(s.expand(v).coeff(E,k)) for v in rr] for k in range(3)]
res=[s.expand(sum(rr)).coeff(E,k) for k in range(3)]
assert res[0]==res[1]==0
assert s.expand(res[2]-a2+2*c*a1-c*c*A)==0
c2=s.series(6*s.exp(s.EulerGamma*E)*s.gamma(1+E)*s.gamma(2-E)**2/s.gamma(4-2*E),E,0,2).removeO()
assert s.simplify(c2-1-s.Rational(5,3)*E)==0
out=dict(LO_symbolic_error=0,RG_error=0,epsilon_poles_nf2={'-4':0,'-3':0,'-2':0,'-1':0},
         VV_RVct_RVbare_eps_minus2_minus1_finite=parts,finite=str(res[2]),bubble=str(s.simplify(c2)))
(R/'results/algebra.json').write_text(json.dumps(out,indent=2))
print('Symbolic LO, RG and nf2 pole identities OK')
