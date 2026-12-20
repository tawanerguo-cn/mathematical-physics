"""Exact check of the rational angular projector against independent Beta moments."""
from flint import fmpq as Q, fmpq_poly as P
from math import comb,prod
from collections import Counter

def check(g):
    # F_i(cos phi)=(1+g_i^2*u^2)/(1+u^2), u=tan(phi/2).
    assert len(g)==8 and all(r>0 for r in g)
    v=P([0,1])
    C,D=P([1]),P()
    for r in g:C,D=C-v*r*D,D+r*C
    den=prod(1+r*r*v for r in g)
    assert den==C*C+v*D*D and C.degree()==4
    a,U,V=(v*D).xgcd(C)
    assert a==1 and U*v*D+V*C==a
    result=[]
    for j in range(8):
        N=(1-v)**j*(1+v)**(7-j)
        # Sum over the four residues 1/C'(v_i) by Lagrange's formula.
        via_nodes=-(N*U%C)[3]/C[4]
        ref=Q(0)
        for r,n in Counter(g).items():
            # Laurent coefficients in 1+r^2*v around the repeated pole.
            f=(v-1)/(r*r)
            top=N(f);bottom=(den//(1+r*r*v)**n)(f)
            seq=[]
            for k in range(n):
                b=(top[k]-sum(u*bottom[k-l] for l,u in enumerate(seq)))/bottom[0]
                seq.append(b)
                m=n-k-1
                ref+=b*Q(comb(2*m,m),4**m)/r
        assert ref==via_nodes
        result.append(str(ref))
    return dict(g=list(map(str,g)),beta_moments=result)
def cases():
    return [check([Q(t) for t in row]) for row in (
      ('2/3','2/3','2/3','3/4','1/3','4/3','7/5','2'),
      ('1','1','1','1/2','3','3','1/2','1'),
      ('3/2','3/2','3/2','3/2','3/2','3/2','3/2','3/2'))]
if __name__=='__main__':print(cases())
