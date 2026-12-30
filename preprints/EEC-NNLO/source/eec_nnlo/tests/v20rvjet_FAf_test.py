"""Check the FAf assembly, endpoint primitives and the new angular Laurent poles."""
import json
from collections import defaultdict
from mpmath import mp
import sympy as s
from flint import fmpq_mpoly_ctx as ring, fmpq_poly as Poly
from v20rvjet_ajoin import assemble,read
from v20rvjet_bweight import box_atom,original_boxes,general,slopes

def evaluate(r,b):
    def val(p):return mp.fsum(mp.mpf(str(x))*b**i for i,x in enumerate(p.coeffs()))
    return val(r.u)/val(r.v)
def test_join():
    out=assemble()
    ref=read('v20rvjet_exact_FAf')
    for tag in ('A3_RV_b','K3q3_epsilon'):
        assert all(s.expand(v-s.sympify(ref[tag][str(i)]))==0 for i,v in out[tag].items())
    K=out['K3q3_epsilon']
    assert K[-3]==s.Rational(67,15) and K[-2]==s.Rational(11624,225)
    assert abs(K[1].evalf(50)-s.Float('11523.576461515977254093550519932737907591890667218',50))<s.Rational(1,10**44)
def test_residues():
    C=ring.get(('t','z','b'))
    t,z,b=C.gens()
    U=ring.get(('a1','a2','a3','a4','a5','a6'))
    L=set((A,nu)for T in original_boxes()[0].values()for A,nu,p in T)
    assert len(L)>=23
    for A,nu in L:
        F=box_atom(A,nu)
        for k in (4,5):
            V=[(p,x)for (p,i),x in F.items()if i in (3,k)and x]
            if not V:continue
            low=tuple(map(min,zip(*(p for p,x in V))))
            den=Poly([1])
            for p,x in V:den=den*x.v//den.gcd(x.v)
            D=defaultdict(int)
            for p,x in V:
                for i,v in enumerate((x.u*(den//x.v)).coeffs()):
                    if v:D[tuple(a-l for a,l in zip(p,low))+(i,)]+=v
            assert not U.from_dict(dict(D)).compose(t,1-t,z,1-z,1-t*z,b),(A,nu,k)
def test_quadrature():
    with mp.workdps(65):
        b=mp.mpf(23)/2;t=mp.mpf('0.43');z=mp.mpf('0.35')
        P=1-t;B=t*z;L=P*z/(1-z)
        def g(X):return b*X**(1+b)/((1+b)*L)*mp.hyp2f1(1,1+b,2+b,-X/L)
        H=[1,P**b,B**b,g(1)-g(P)-g(B)]
        X,W=mp.gauss_quadrature(44,'legendre')
        pts=[((1+x)/2,w/2)for x,w in zip(X,W)]
        for A,nu in [(1,(0,0,0,1)),(2,(0,0,0,0)),(2,(0,1,1,1)),(2,(2,0,0,1)),(2,(0,2,0,1))]:
            a,c,d,e=nu
            ref=mp.fsum(w*v*x**a*(1-x)**c*y**d*(1-y)**e*(x*(1-t*y)+(1-x)*B*(1-y))**(b-A)
                        for x,w in pts for y,v in pts)
            got=mp.fsum(evaluate(r,b)*H[i]*mp.fprod(u**j for u,j in zip((t,P,z,1-z,1-B),p))
                        for (p,i),r in box_atom(A,nu).items()if i<4)
            assert abs(got-ref)<mp.mpf('2e-26'),(A,nu,got-ref)
        b=mp.mpf('0.75');u=mp.mpf('0.16');z=mp.mpf('0.52')
        m=u+z-2*u*z;D=4*u*(1-u)*z*(1-z)
        R={h:mp.gauss_quadrature(104,'jacobi',b+mp.mpf('.5')+h-1,b+mp.mpf('.5')+h-1)for h in (0,-1)}
        def moment(a,c,h=0):
            return D**h*mp.fsum(w*(m+mp.sqrt(D)*x)**a*(1-m-mp.sqrt(D)*x)**c for x,w in zip(*R[h]))/mp.beta(mp.mpf('.5'),b+mp.mpf('.5'))
        for j,x,y,h in [(0,1,2,-1),(1,2,-1,0),(2,-1,2,0),(2,-1,5,-1)]:
            a,c=[b*i for i in slopes(j)]
            H=[moment(a,c),(u-z)*moment(a-1,c),(1-u-z)*moment(a,c-1)]
            got=mp.fsum(D**d*(u-z)**i*(1-u-z)**k*u**l*z**s0*evaluate(w,b)*H[y0]
                for (d,i,k),T in general(j,x,y,h).items() for (l,s0,y0),w in T.items())
            ref=moment(a+x,c+y,h)
            assert abs(got-ref)<mp.mpf('1e-20'),(j,x,y,h,got-ref)
if __name__=='__main__':
    test_join();test_residues();test_quadrature()
    print('FAf assembly, ordinary box residues, Feynman and angular quadratures passed')

