"""CDR extension of the identical-flavour triple counter, both parent legs.
The matching uses only its simple pole.  The finite part separates qgg from
the combined v10 quark-parent kernels. No numerical fit is used.
"""
import json,sys
from math import prod
import numpy as np
from scipy.special import hyp2f1
from v9shape import root,x,y,z,a,b,c,e,s,O,average
import v10ibp as R
import sympy as sy

def generate():
    data=json.loads((root/'data/v4b_tree.json').read_text(encoding='utf8'))
    # v9 central fraction x is the momentum of leg 3. Internal edges a,b,c
    # are 23,34,24. Keep the single unsymmetrized anchor.
    m=(y,x,z,a,c,b)
    t=x+y;w=x+z
    P=O
    for tag,j,D,row in data['rows']:
        if tag!=4:continue
        k=D.count(14)
        assert D.count(6)==D.count(12)==1 and D.count(7)+D.count(13)+k==2
        assert all(sum(r[3:])>=k for r,co in row)
        v=sum((prod(q**int(i)for q,i in zip(m,r))*co
               for r,co in row if sum(r[3:])==k),O)
        P+=v*(4-2*e)**j*s**(2-k)*t**(7 not in D)*w**(13 not in D)
    assert not P%(128*(1-e))
    P=P/(128*(1-e))
    Q=-(2*x*y*z*s*s+((y*b-z*a)*(y+z)+x*c*(z-y))*(z-y)*s+2*c*(x*c-(y+z)*(a+b))*t*w)
    assert P.subs({10:0})==Q
    # Pad the internal denominator to the common convention a b c s^2.
    shape=average(P*c,a*b*c*s*s*t*w)
    assert not shape[0][0] and not shape[1][0]
    return P,shape

def reduce(shape):
    def embed(z0):
        return sum((co*R.x**int(j[5])*R.y**int(j[6])*(-R.b)**int(j[10])
                    for j,co in z0.terms()),R.one*0)
    u=[]
    for k in (2,3):
        p,d=map(embed,shape[k])
        if k==2:p*=R.Y*R.Z;d*=R.x
        q=p*(R.DG if k==2 else R.DR)*R.b*(1+R.b)
        assert not q%d
        f=q/d
        u.append(R.sym(f)if k==2 else R.s3(f))
    g=R.solve(True,6,{'E':u[0]})
    r=R.solve(False,15,{'E':u[1]*g['E'][0]-g['E'][2]})
    return R.simp(g,r)['E']

def exact(tab):
    d=sy.Symbol('b');Z,V,T=sy.symbols('Z2 Z3 Z4')
    M={'base':sy.Rational(1,2)-9*d/4,
       'cross':Z-7*d*V+45*d*d*T/2,
       'Gcross':Z-8*d*V+123*d*d*T/4}
    def parse(x):return sy.sympify(x.replace('^','**'))
    J=sum(M[k]*parse(a)/parse(b) for k,(a,b) in tab.items())
    result=sy.series(J*(1-2*d)/(2*d),d,0,1).removeO().expand()
    assert result.coeff(d,-1)==sy.Rational(13,4)-3*Z+2*V
    assert result.coeff(d,0)==-sy.Rational(175,8)+6*Z+21*V-33*T/2
    return [str(result.coeff(d,j)) for j in (-1,0)]

def check(shape,d,n=112):
    # Compare the two raw angular coefficients directly with the reduction
    # at positive b.  No evaluation of a combined v10 colour row occurs.
    v,w=np.polynomial.legendre.leggauss(n)
    r=(1+v)/2
    t=r*r/(r*r+(1-r)**2)
    Jac=w*t*(1-t)/(r*(1-r))
    p,q=np.meshgrid(t,t)
    L=(1-q)/(1-p*q);M=(1-p)/(1-p*q)
    X=(1-p)*L;Y=p*L;Z=q*M
    weight=np.outer(Jac,Jac)*L*M/(1-p*q)*(X*Y*Z)**d
    G=hyp2f1(1,1,1+d,p*q)
    def val(f):
        return sum(float(c)*X**int(j[5])*Y**int(j[6])*(-d)**int(j[10])
                   for j,c in f.terms())
    assert shape[2][1]==e*(1-y)**2*(x+y)**2 and shape[3][1]==-shape[2][1]
    lhs=np.sum(weight*(val(shape[3][0])-G*val(shape[2][0]))/(d*(L*M)**2))
    base=np.sum(weight)
    cross=np.sum(weight/(L*M))
    gcross=np.sum(weight*G*(1-p*q)/(L*M))
    rhs=base*(2*d**3+7*d*d+23*d+13)/(1+2*d)+cross*(2*d+4)/d-gcross*(8*d+4)/d
    return dict(b=d,raw=float(lhs),reduced=float(rhs),difference=float(lhs-rhs))

def main():
    P,shape=generate()
    tab=reduce(shape)
    series=exact(tab)
    checks=[check(shape,d) for d in (1.,1.5,2.)]
    assert max(abs(x['difference'])for x in checks)<1e-10
    report=dict(normalization='eta=1, b=-epsilon, both quark parents; times (1,-1/2,0)',
                numerator=str(P),numerator_variables='x=leg 3, y=leg 2, a=s23, b=s34, c=s24, e=epsilon',
                denominator='a*b*(a+b+c)^2*(x+y)*(1-y)',
                masters=tab,powers=[-1,0],coefficients=series,checks=checks)
    print(series,checks)
    if '--save'in sys.argv:
        (root/'results/v20ident_cdr.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()


