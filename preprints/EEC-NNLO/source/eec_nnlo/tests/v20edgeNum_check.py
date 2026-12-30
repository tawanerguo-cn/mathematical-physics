"""Exact coordinate, first beta term and kernel checks for H."""
from fractions import Fraction as F
from itertools import permutations
import json
import mpmath as mp
import v20edgeNum as N


def point(a,b,t,y,v):
    s=a/(1-a)
    u=b/(1-b)
    A=1+u
    B=1+s
    w=1+s/A
    r=w*t/(1-t)
    Y=(w+r)*y/(1-y)
    X=A+s
    K=A*(1+r)+s
    P=K+A*Y
    S=B+r+Y
    c=Y*r*A*A/(P*X)
    q=Y*s*K/(P*X)
    d0=v+(1-v)*X*(B+r)/(B*K)
    d1=v+(1-v)*X/B
    dm=v+(1-v)*X*(B+r*A)/(B*K)
    R=q*v*dm**2/((1+c*v)*d0*d1)
    jac=w*(w+r)/((1-a)*(1-b)*(1-t)*(1-y))**2
    integrand=jac*Y*(1+c*v)*R/(s*S**4*K*K*B*v)
    h=1-a*b
    D=h+a*b*(1-t)*(1-y)
    J=1-t+t*y*v
    W=1-a*b*t*(1-v)
    P0=1-b+(1-a)*b*(1-v)
    P1=1-b+(1-a)*b*t*(1-v)
    assert R==a*v*y*P1**2/((1-a)*P0*W*J)
    assert integrand==h*(1-a)**2*y*y*(1-y)*(1-t)*P1**2/(P0*W*D**4)
    assert integrand<=((1-a)/h)**2*y*y*(1-y)
    assert R<=a/(1-a)
    return R


def run():
    pts=list(permutations([F(1,17),F(1,3),F(2,5),F(4,7),F(19,20)]))
    R=[point(*p) for p in pts]
    raw=json.loads((N.ROOT/'results/v20edgeNum.json').read_text(encoding='utf-8'))
    assert str(N.beta_prefix(0,1))=='259/12960'
    assert raw['beta'][0]['minus_H_partial']=='259/12960'
    with mp.workdps(65):
        samples=[mp.mpf(r.numerator)/r.denominator for r in R]
        values=N.run(['2 '+mp.nstr(x,36) for x in samples],ext=True)
        errors=[]
        for x,y in zip(samples,values):
            g=2-3*((1+x)*mp.log1p(x)-mp.polylog(2,-x))/x
            errors.append(float(abs(mp.mpf(y)-g)/(1+abs(g))))
    out=dict(exact_rational_events=len(R),extended_kernel_max_scaled=max(errors),
             first_beta_term="259/12960")
    assert max(errors)<2.e-15
    print(out)
    (N.ROOT/'results/v20edgeNum_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')


if __name__=='__main__':
    run()
