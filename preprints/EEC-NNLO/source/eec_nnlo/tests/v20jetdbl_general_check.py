"""Endpoint, rational-integration and crossed-ray checks, independent of large caches."""
import v20jetdbl_general as gen
from v20jetdbl_general_quad import *
from v20jetdbl_general_gpl import from_terms,linear,numeric,rational_letter

def check():
    Z=mzv(6)
    x=ring().gens()[0]
    N=Mat([[0,1],[0,0]])
    # b^2 FP int log(x) x^(-2) (1+x)^(-b) dx.  Inversion swaps the two ends.
    p=sy.pi
    expected=[0,0,0,-p**2/6-1,sy.zeta(3)+p**2/6,-11*p**4/360-sy.zeta(3),
              p**4/90+p**2*sy.zeta(3)/6+2*sy.zeta(5)]
    for i in (0,1):
        H={fkey(x):(eye(2)-N if i else N),fkey(1+x):-eye(2)}
        A={(0 if i else -2,0):Mat([[1,0]]+[[0,0]]*6)}
        C=join(zero(1,Z.r),Z.base)
        L=Stage(H,(0,));L.E=eye(L.dim);L.out=zero(L.dim,1);L.outconn={}
        h1=terminal(A,L);h2=sum(forward(A,L).values(),zero(7,L.dim))
        assert h1==h2
        a=gen.close(L,C,Z,h1,6);b=integrate(H,A,C,Z,0)
        assert a==b and not any(sy.expand(t-v)for t,v in zip(a,expected,strict=True))
    report={'nilpotent_both_ends':list(map(str,expected)),'matches_forward':True}
    # Completely independent elementary integrations with a surviving quadratic.
    F=[X,Poly([1,3,3])];M=[zero(1),zero(1)]
    exact=p/(3*sy.sqrt(3))
    numbers=[]
    for d in (1,2):
        A={(0,-d):Mat([[1],[0],[0],[0]])}
        V=solve(F,M,Z.base,Z,rational(F,M,A))
        val=numeric(V,38)[1]
        assert abs(val-(d*exact-(d-1)).evalf(39))<sy.Float('1e-36')
        numbers.append(str(val))
    report['quadratic_at_orders_1_2']=numbers
    # Check an interior removable singularity and deliberately reject a genuine pole.
    a=linear(sy.Rational(1,2));u=linear(0);b=linear(-1)
    audit={}
    V=from_terms([(0,(a,u),1),(0,(a,),sy.log(2)),(1,(u,b),1),(2,(b,u),1)],2,True,audit)
    exact=[p**2/3+sy.log(2)**2/2,p**2/6,-p**2/6]
    vals=numeric(V,38)
    assert all(abs(q-e.evalf(39))<sy.Float('1e-36')for q,e in zip(vals,exact,strict=True))
    try:from_terms([(0,(a,),1)],0)
    except ArithmeticError:audit['genuine_pole_rejected']=True
    else:raise AssertionError('genuine pole accepted')
    audit['values']=list(map(str,vals))
    report['positive_half']=audit
    # Compare the two opposite orientations to direct continuations of the GPL.
    for v in [Q(-1,2),Q(-2)]:
        T={(1,(1,),0):1,(2,(0,1),0):1,(3,(1,0),0):1}
        V=gen.reduce_words(T,(0,v),Z,3)
        W=from_terms([(k,tuple(linear((0,v)[i])for i in w),q)for (k,w,z),q in T.items()],3)
        assert all(abs(x-y)<sy.Float('1e-33')for x,y in zip(numeric(V),numeric(W),strict=True))
    report['mobius_both_orientations']=True
    print(report)
    (results/'v20jetdbl_general_checks.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':check()

