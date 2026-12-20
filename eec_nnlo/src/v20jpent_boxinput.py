"""Inverse-propagator division, followed by a single measured-plane integration by parts."""
from functools import lru_cache
import sympy as s
from v20rvjet_scalar import rows
p,q,f,x,y,r,b,v=s.symbols('p q f x y r b v')
L,V0,V1,V2,V3=s.symbols('L V0 V1 V2 V3')
a0,a1,a2,a3=al=s.symbols('a0:4')
trace=(L,V0,V1,V2,V3)
F=p+q+f;H=x+y+r
G=(f*x-p*r-q*y)**2-4*p*q*r*y
def simple(V):
    return s.expand(V.subs({x:1-v,q:1-f-p,y:v-r},simultaneous=True))
@lru_cache(None)
def traces():
    out={}
    for c,E,N,P in rows():
        if c=='FAf' and N==(0,1,3,7,15):
            seq=[p,q,x,f,y,r,*trace,4+2*b]
            raw=sum(s.Rational(u)*s.prod(w**k for w,k in zip(seq,ep)) for ep,u in P)
            out[E[-1]]=s.expand(raw)
    return out
@lru_cache(None)
def div(E):
    v0=traces()[E]
    q0=[]
    for i,k in enumerate(trace):
        cv=[0,0,-p,-q-f,-H][i]
        q0.append(s.cancel((v0-v0.subs(k,cv))/(k-cv)))
        v0=v0.subs(k,cv)
    num=[s.expand(a-c)for a,c in zip(q0,q0[1:4]+[0,0])]
    D=[L,L+V0,L+V0+V1+p,L+V0+V1+V2+F,V3+H]
    assert s.expand(v0+sum(a*c for a,c in zip(num,D))-traces()[E])==0
    return v0,num
@lru_cache(None)
def primitive(E,det):
    polynomial=s.Poly(simple(div(E)[0]),p if det!=1 else r)
    uv=polynomial.gens[0];slope=(1,4,-2)[det]
    return sum(c*uv**j/(j+slope*b+int(det==1)) for (j,),c in polynomial.terms())
@lru_cache(None)
def source(det):
    # Return X*Gram*[beta,A_ij], with X=p for 12,01; X=r for 02. Only off-diagonals enter.
    W=-f*r+f+p*v+r-v
    T=f*r-f+p*v-r+v
    B=-f*r+2*f*v-f+p*v+r-v
    C=f*r+f+p*v-r-v
    if det!=1:
        return (-p*B,(a1*f*(r-v)*W,
             a0*(f*r**2-2*f*r+f+p*r*v-2*p*r+p*v-r**2+r*v+r-v),
             -(a0+f*a1)*(v-1)*T,
             p*(a0*(v-1)*T-a2*(r-v)*W)))
    return ((f+p-1)*W,(-a1*f*r*B,
              -a0*r*(f*r-f+p*v-2*p-r-v+2),
              (a0+f*a1)*(v-1)*C,
              p*(-a0*(v-1)*C+a2*r*B)))
@lru_cache(None)
def box(E,det):
    direct=div(E)[1][4].subs(V3,-x*a1-(x+y)*a2-H*a3)
    correction=-(1-2*b)*primitive(E,det)*source(det)[0]
    return direct,correction
def boxinput(det,E=None):
    """det 0=12, 1=02, 2=01 of the original legs, i.e. standard 0,1,2 in the reversed order.
    Yields (A0,nu,(p,q,f,x,y,r,1−x,Gram),coeff) before measurement, Gamma and common factors.
    E=7,14 selects one topology, or None for the sum. Here Gram is negative in the interior.
    """
    out={}
    for k in ([E] if E else (7,14)):
        for m,h in enumerate(box(k,det)):
            for ex,c in s.Poly(h,p,q,f,x,y,r,v,*al).terms():
                P,Q,J,X,Y,R,U,*nu=ex
                key=2,tuple(nu),(P,Q,J-1,X,Y,R,U-int(k==14),-m)
                out[key]=out.get(key,0)+c
    for key,v0 in out.items():
        if v0:yield *key,str(s.factor(v0))
if __name__=='__main__':
    for j in range(3):
        r0=list(boxinput(j))
        print(j,len(r0),list(zip(*[(min(x),max(x))for x in zip(*(k for a,n,k,v0 in r0))])))


