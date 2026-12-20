"""Exact checks on the angular dlog systems in the three coordinate charts."""
from v20jettwin_alphabet import *
from v20jettwin_beam import beam
from v20jettwin_conn import angular as pair
from v20jettwin_conn import push,DX
from v20input import results
import json
from time import perf_counter
def run():
    tic=perf_counter();n=nbeam()
    # Recover the two-pole derivatives as rational identities in independent
    # X,U,V. This does not rely on interpolation samples or numerical fits.
    u,v=s.symbols('u v')
    repl={h:u+v,t:v/u}
    a,d,z,g=[s.factor(f.subs(repl,simultaneous=True))for f in (1/X,1/Y,Q,G)]
    subst={A:a,B:d,q:z}
    assert not s.factor(D.subs(subst)+g*g)
    C=s.Matrix(equations()).subs(subst)
    reduced=[s.factor(f.subs(repl,simultaneous=True))for f in atoms]
    for x in (X,u,v):
        for k in range(6):
            b0=sum(f.diff(x)*y for f,y in zip((a,d,z),C[:,k]))
            b1=sum(m[6,k]*f.diff(x)/f for f,m in zip(reduced,n))
            assert s.factor(s.together(b0+g*b1))==0,(k,x)
        print('rational identity',x,round(perf_counter()-tic,2),flush=True)
    M=angular();check_flatness(M)
    stored=json.loads((results/'v20jettwin_107_matrices.json').read_text(encoding='utf-8'))
    for A0,B0 in zip(M,stored):
        assert A0==s.Matrix([[int(B0[str(i)].get(str(j),0))for j in range(21)]for i in range(21)])
    x,r,z=s.symbols('x r z')
    F=[x,x+1,x+r/z,x+r,x+1/z,r,r-1,r-z,r-1/z,z,z-1,z+1]
    X0,S0=pair()
    from v20jettwin_conn import pair as base_pair
    M0,M1=base_pair()
    f=(1+x)*(z*x+r)/((x+r)*(1+z*x))
    w=x**3*r**2*z**2*(1-r)/((1+x)**3*(z*x+r)**3*(1-z)**2)
    for u0 in (x,r,z):
        T=sum((m*y.diff(u0)/y for m,y in zip((*X0,*S0),F)),s.zeros(3))
        V=w.diff(u0)/w*s.eye(3)+M0*f.diff(u0)/f-M1*f.diff(u0)/(1-f)
        assert (T-V).applyfunc(s.factor)==s.zeros(3)
    Z=beam()
    P=[sum((m*f.diff(g)/f for m,f in zip(Z,F)),s.zeros(4))for g in (x,r,z)]
    for L,R in combinations(P,2):assert (L*R-R*L).applyfunc(s.factor)==s.zeros(4)
    data=dict(two_external_pole_rational_identities=18,gram_rationalization=True,stored_matrices=18,
              recoil_log_derivatives=3,external_pole_curvature_zero=True)
    (results/'v20jettwin_angular_checks.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print('verified',round(perf_counter()-tic,2))
if __name__=='__main__':run()
