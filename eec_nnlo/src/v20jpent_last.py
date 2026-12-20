"""Sources from the common remaining color direction, normalized to FAA."""
from v20jpent_master import full0,together0
from v20jpent_full import src,add,R,b,Q,defaultdict,lru_cache
import sympy as s
p,q,f,v,r,d,y=s.symbols("p q f v r d y")
@lru_cache(None)
def decompose(det):
    if det!=1:
        V=s.cancel(together0(full0(det,'FAA'),1)*(1-p-f)*y*(1-y))
        assert not V.has(p)
        return V,
    V=together0(full0(1,'FAA'),2)
    terms=[]
    for m in (s.S.One,v,v-1):
        z=s.factor(s.cancel(V*(r-m)).subs(r,m))
        terms.append(z)
        V=s.cancel(V-z/(r-m))
    X=1-v;Q0=1-f-p
    T=[s.cancel(z*X*Q0)for z in [V,*terms]]
    assert s.Poly(T[0],r).degree()<=1
    return tuple(s.expand(z.subs(p,1-q-f))for z in T)
@lru_cache(None)
def lastprimitive(det):
    out=defaultdict(R)
    if det!=1:
        sig=(1,0,-2)[det]
        for (j,l,k,m),val in s.Poly(decompose(det)[0],f,r,y,d).terms():
            pw=(0,0,j,0,k-1,l,0,-1,0)
            out[pw,'p']+=R(val)*b**m/(sig*b)
    else:
        for g,T in zip((0,'r','v','z'),decompose(det)):
            for (n,m,a,k,l),val in s.Poly(T,q,f,v,r,d).terms():
                if not g:
                    pw=(0,n-1,m,-1,0,k,a,0,0)
                    out[pw,0]+=R(val)*b**l/(k+1+4*b)
                else:
                    assert not k
                    pw=(0,n-1,m,-1,0,-1,a,0,0)
                    coeff=R(val)*b**l/(4*b)
                    out[pw,0]+=coeff;out[pw,g]-=coeff
    return {k:v for k,v in out.items()if v}
@lru_cache(None)
def last(i,det):
    """(powers,nu,eta,A,h,coeff) for a single original detector, FAA only.
    * h=0 is the unit branch, h='p' denotes H_sigma(p/(1-f))/(1-f) [INCLUDES 1/(1-f)]
      sigma=1,-2 for det=0,2 respectively.
    * h='r','v','z' denote H4(r), H4(r/v), H4(r/(v-1)) respectively with v=1-x.
    * H_a(s) = 2F1(1,a*b;1+a*b;s). Keep the signs as is.
    * Remaining conventions agree with rpole(i). No norm/measurement/Gamma, Gram^(-g).
    """
    D=defaultdict(R)
    for (pw,h),val in lastprimitive(det).items():
        for shift,nu,w in src(i,det):
            D[add(pw+(0,),shift),nu,h]+=val*w
    return [(pw,nu,0,2,h,a)for (pw,nu,h),a in D.items()if a]
if __name__=='__main__':
    for j in range(3):
        print(j,len(lastprimitive(j)),[len(last(i,j))for i in range(5)],flush=True)

