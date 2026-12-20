"""Independent three-ray check of the shifted D^b/E bubble at J7."""
from v20endFAJ7red import read,results
from v20jetmix import tensor,leg
from v20jetdbl_stage import gamma_ratio,join
from v20treecalc import action,mzv
from v20jetr import ring
from v20rayform import Set,Mat,add,Q
from v20jetone_exact import mult
from collections import defaultdict
import sympy as s
import json

b=s.Symbol('b')
C=(2*(1+b)*(b**2-b+2),-(1+b)**3,0)

def numerator(c):
    # Independent collection of the terms in which Q cancels.
    t,R,S=s.symbols('t R S')
    Y=1-t
    factors=(t,Y,R,1+R,S,1+S,t+S)
    H=defaultdict(int)
    for (I,p,J),V in read(c).items():
        if I!=(7,13):continue
        assert J==(7,)
        for j,(a,r,y,z),D,w,_ in V:
            for m,e,l,k,q in tensor(D):
                if (m,e)!=(-1,-1):continue
                for rev,v,o,h,u,d,f in leg(l,k):
                    assert rev in (-1,0)
                    powers=(a+v+1,y+o,r+2,-1,z+h+1,u,d)
                    H[abs(rev),powers]+=b**j*s.Rational(str(q*f*w))
    W=[0,0]
    for (i,K),v in H.items():W[i]+=v*s.prod(a**j for a,j in zip(factors,K))
    common=C[c]*R*t/(1+R)
    assert not s.cancel(W[0]-2*common*(1+2*b)*(t-Y))
    assert not s.cancel(W[1]-common*(2+3*b-b*(Y+R)/(t+S)))

def integral(order):
    # Variables x=t/(1-t), R, S. At x=0 the G_t tangent is 2*gamma-1.
    x,R,S=ring().gens()[:3]
    X=1+x
    N=x+X*S
    T=1+R+S
    D={}
    for f,p,q,g in ((x,3,2,-1),(X,-6,-6,0),(R,2,2,0),(1+R,0,0,0),
                    (S,1,0,1),(1+S,1,0,-1),(N,0,2,0),(T,-8,-8,0)):
        add(D,f,Mat([[p,0],[g,q]]))
    Z=mzv(6)
    a=[Q(0)]*Z.r
    for u in gamma_ratio((1,1),(2,),6):
        for term in s.Add.make_args(u):
            if term:
                coeff,key=term.as_coeff_Mul()
                a[Z.basis.index(key)]+=Q(str(coeff))
    initial=join(Z.base,2*Mat([a])-Z.base)
    K=Set(D)
    A={}
    def emit(i,a,d,*extra):
        z,k=K.product([(R,1),(1+R,-1),(x,1),(X,-3),(T,-5),*extra])
        if k not in A:A[k]=Mat(7,2)
        A[k][0,i]+=z*a
        A[k][1,i]+=z*d
    emit(0,2,4,(x,1),(X,-1))
    emit(0,-2,-4,(X,-1))
    emit(1,2,3)
    emit(1,0,-1,(N,-1))
    emit(1,0,-1,(R,1),(X,1),(N,-1))
    return action(D,A,order,Z,6,C=initial)

def verify():
    for c in range(3):numerator(c)
    V=integral((0,1,2))
    assert V==integral((0,2,1))
    assert not any(V[:3])
    z=s.zeta
    p=s.pi**2
    reference=([s.Rational(1,9),-p/9-s.Rational(2,3),-s.Rational(8429,1296)+16*p/27+38*z(3)/3,
               -203*z(3)/2-41*p**2/36-6937*p/1296+s.Rational(525251,2592)],
              [-s.Rational(1,36),s.Rational(7,72)+p/36,-19*z(3)/6-17*p/216+s.Rational(10337,5184),
               -s.Rational(239987,5184)+5269*p/5184+419*z(3)/24+41*p**2/144])
    H=mult(gamma_ratio((2,-2),(3,),6),V)
    out={}
    for i in (0,1):
        r=s.series(4*C[i]/((1+b)*(4+7*b)),b,0,7).removeO().expand()
        v=mult(H,[r.coeff(b,j)for j in range(7)])
        print(i,v,flush=True)
        assert all(not s.expand(v[j+3]-q)for j,q in enumerate(reference[i]))
        out[i]={j-5:str(q)for j,q in enumerate(v)}
    data=dict(scope='D^b/E term already included in J7mix, after division by 4+7*b',b=out)
    (results/'v20endFAJ7bubble.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':verify()
