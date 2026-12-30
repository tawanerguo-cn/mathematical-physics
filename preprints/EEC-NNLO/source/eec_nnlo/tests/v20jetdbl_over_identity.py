"""Exact rational, off-cut tests including the reconstruction and projected normalization."""
from v20jetdbl_over import *
import json
def point(V):
    f=dict(zip((x,y,r,s,E,U,R,F,Z,b),map(q.Rational,V)))
    g=lambda value:q.sympify(value).subs(f)
    XX=tuple(g(z)for z in X0)
    DD=tuple(g(z)for z in D0)
    poles={7:g(A0),13:g(T0),15:g(W0)}
    def term(j,xp,dp,w,*args):
        return q.Rational(str(w))*g(b)**j*evaluate(XX,xp)*evaluate(DD,dp)
    V=sum(term(*row)for L in split60(4)[0].values()for row in L)
    rem=sum(sum(term(*row) for row in L)/q.prod(poles[i]for i in I)for (I,p,J),L in read().items())
    total=0
    # Independent closed lowering coefficients, in order E^-2, E^-1, E^0.
    coeff=[[-2*y**3*(b+1)*(2*b-1)*(3*b-1)/(r*x),
            -y**2*(b-1)*(b+1)*(b+4)*(2*b-1)/(2*x)],
           [2*y**3*(b+1)*(2*b-1)*(3*b-1)/r**2,
            2*y**2*(b-1)*(b+1)*(3*b-1)/r,
            y*(b-1)*(b+1)*(2*b-1)*(3*b-1)/4]]
    for i,h0 in enumerate([s*U,s*Z]):
        ff={**f,A:poles[7],T:poles[13],W:poles[15],H:g(h0)}
        G=chart(i)[1]
        d=G.diff(E)
        for m,y0 in enumerate(coeff[i],start=-2):
            G0=G.subs(ff)
            slope=d.subs(ff)
            total+=g(y0/(s*h0))*(m*g(E)**(m-1)*G0+g(b)*g(E)**m*slope)
    master=g(alpha*x*y*sum(X0)/(s**2*U))
    diff=g(B)*V-total-master-rem*q.prod(poles.values())
    assert diff==0,diff
    return str(diff)
def check():
    tests=[(2,3,5,7,11,13,17,19,23,q.Rational(1,7)),
           (3,5,1,6,2,4,1,3,6,q.Rational(-3,17)),
           (9,4,6,5,5,10,4,9,3,q.Rational(8,5))]
    records=[(list(map(str,v)),point(v))for v in tests]
    print('identities',records)
    (results/'v20jetdbl_over_identity.json').write_text(json.dumps(records,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()

