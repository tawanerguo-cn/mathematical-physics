"""Remaining source in the FFF - 2 FAA channel, detector 02 only."""
from v20jpent_master import full0,together0
from v20jpent_full import src,add,R,b,Q,defaultdict,lru_cache
import sympy as s
p,q,f,v,r,d=s.symbols("p q f v r d")
@lru_cache(None)
def residue():
    L=[together0(full0(1,c),2)for c in ('FAA','FFF')]
    V=s.cancel(L[1]-2*L[0])
    S=(d+1)*((d-3)*v*(v-1)-2)/(v-1)
    H=s.cancel((V-S/(r-1))*(1-v)*(1-f-p))
    assert s.Poly(H,r).degree()==1
    # H/(x q) + S/(r-1).  d is the polynomial variable b, not spacetime dimension.
    return s.expand(H.subs(p,1-f-q)),s.cancel(S*(1-v))

@lru_cache(None)
def rprimitive():
    H,S=residue();out=defaultdict(R)
    for (n,m,a,k,l),val in s.Poly(H,q,f,v,r,d).terms():
        pw=(0,n-1,m,-1,0,k,a,0,0)
        out[pw,0]+=R(val)*b**l/(k+1+4*b)
    for (a,l),val in s.Poly(S,v,d).terms():
        pw=(0,0,0,-1,0,-1,a,0,0)
        coeff=R(val)*b**l/(4*b)
        out[pw,0]+=coeff;out[pw,1]-=coeff
    return {k:v for k,v in out.items()if v}

@lru_cache(None)
def rpole(i):
    """Rows (powers,nu,eta,A,Hflag,coeff). i=0,1,2,3,4 and Hflag=0 or 1.
    Returns the FFF-2*FAA remainder after differentiating r at fixed x,p,f.
    H(r)=2F1(1,4b;1+4b;r); includes -source, dimension d=4+2b and 1/(4b).
    Powers=(p,q,f,x,y,r,1-x,1-y,1-r,g), g=1 denotes Gram^(-1).
    Gamma(A-b), detector 02 in the original labels (det=1), and norm NOT included.
    """
    D=defaultdict(R)
    for (pw,h),val in rprimitive().items():
        for shift,nu,w in src(i,1):
            D[add(pw+(0,),shift),nu,h]+=val*w
    return [(pw,nu,0,2,h,a)for (pw,nu,h),a in D.items()if a]
if __name__=='__main__':
    print(residue())
    for i in range(5):
        a=rpole(i)
        print(i,len(a),min(v.val()for pw,nu,eta,A,h,v in a),set(nu for pw,nu,*_ in a))

