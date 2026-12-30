"""All powers of z for the b^-2 coefficient of the Fff RV01 lane."""
from v20rfguard import guard
if __name__=='__main__':guard(510)
import json
from v20input import results
from v20kernel import routes
from v20r01_source import selected
from v20r01_next import path
from v20r01_project import project
from v20r01_reduce import xstage,Pstage
from v20r01_sum import answer
cases=[v for v in selected() if any(colors0==5 for *_,colors0 in routes('RV')[v[0]][-1])]
assert [v[0] for v in cases]==[11,17]
assert [v[2]for v in cases]==[(3,3,3,7,7),(3,3,3,7,11)]
import sympy as s
from v20rmv_one import loop_rows,colors
G,A,B,C,h,a,P=s.symbols('G A B C h a P')
x,z,f,d=s.symbols('x z f d')
D=P**2-4*G
M=A/2+(A*(P-2*G)-2*G*C)*(h-P/2)/D
V=(A**2-(A*(P-2*G)-2*G*C)**2/D)*(1-4*(h-P/2)**2/D)/8
r=0
for g in (11,17):
 H=0
 for (c,Q,t),v in loop_rows(g).items():
  if colors[c]!='Fff':continue
  p=v.series(0)
  assert min(p,default=-1)>=-1
  H+=p.get(-1,0)*s.prod(z**u[0]for z,u in zip((G,a,A-a,h-G-a,B-h+G+a,C),Q))
 N=s.Poly(s.cancel(H*G**2),a)
 assert N.degree()==2
 H0=N.nth(2)*(M**2+V)+N.nth(1)*M+N.nth(0)
 R=s.diff(H0,h).subs(h,0) if g==11 else (H0.subs(h,0)+H0.subs(h,P))/P
 r+=R.subs({A:x-G,B:P-x-G,C:1-P+G})
r=s.factor((r+r.subs(x,P-x))/4)
r=s.factor(r.subs({G:P**2*(1-d**2)/4,x:P*f}))
r=s.factor((r+r.subs(f,1-f))/2)
r=s.factor(s.rem(s.together(r).as_numer_denom()[0],f**2-f+(1-d**2)/(4*z),f)/s.together(r).as_numer_denom()[1])
Y=s.factor(s.integrate(r,(P,0,2/(1+d)))/(d*z**2))

T,L=s.symbols("T L")
F=-88/(45*z**2*(d + 1)**3) - 4*(35*z - 24)/(45*z**3*(d + 1)) - 4*(29*z - 22)/(45*z**3*(d + 1)**2) + (125*z - 91)/(45*d*z**3) - 2*(4*z - 5)/(15*d**3*z**3) + (z - 1)/(5*d**5*z**3)
J1=T+L/(2*z)
J2=(s.S.Half-(1-z)*(T-J1))/z
J3=(s.S.One/4+J2-2*(1-z)*(T-J1-J2))/(2*z)
F0=-88*J3/(45*z**2) - 4*(35*z - 24)*J1/(45*z**3) - 4*(29*z - 22)*J2/(45*z**3) + (125*z - 91)*T/(45*z**3) - 2*(4*z - 5)/(15*(1-z)*z**3) + (z - 1)*(1-z/3)/(5*(1-z)**2*z**3)

assert s.cancel(Y-F)==0
formula=-((12*z**2-12*z+22)*L+(15*z**3-5*z**2)*T+4*z**2+22*z)/(45*z**5)
assert s.cancel(F0-formula)==0

def coef(n):
 return (s.S(12)/(n+3)-s.S(12)/(n+4)+s.S(22)/(n+5)-s.S(15)/(2*n+5)+s.S(5)/(2*n+7))/45
ser=s.series(formula.subs({T:s.atanh(s.sqrt(z))/s.sqrt(z),L:s.log(1-z)}),z,0,12).removeO().expand()
assert not s.expand(ser-sum(coef(k)*z**k for k in range(-1,12)))
for n in (-1,0,1,2,3):
 if n<2:
  f0=results/('v20r01_sum.json' if n<=0 else 'v20r01_next1_poles.json')
  rows=json.loads(f0.read_text(encoding='utf8'))['terms']
 else:
  R=project(cases,n,path(n))
  K={i:v for (c,k,i),v in R.items()if c==5 and k==n}
  rows=answer([((5,n,j,i),v)for (j,i),v in Pstage(xstage(K)).items()],top=-2)
 assert [s.sympify(q)for c,k,e,j,q in rows if c=='Fff'and k==n and j==-2]==[coef(n)]
out=dict(scope='Bare RV01 Fff b^-2. z^(2b) removed, sums n >= -1.',cases=[11,17],F=str(formula),T='atanh(sqrt(z))/sqrt(z)',L='log(1-z)',check=[[n,str(coef(n))]for n in range(-1,4)])
print(out)
(results/'v20r01nf2.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
