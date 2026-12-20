"""Exact hard-collinear and soft contributions at m=0 before and
after Mellin integration, including the nonuniform marked soft scaling."""
from v20four_gpl import Rat,ring,Q,X,Y,z,k,b,q,description,trunc
from v20four_k import accum,parse
from math import factorial
from functools import lru_cache

@lru_cache(None)
def terms():
    A=X-q;B=Y-q
    H=[q,A,B]
    scale=(1-q)
    phase=z*(1-z)*(X*Y)**2*scale
    S=z*scale/(1-z)
    J=(X*Y)**2/(2*(1-z*k))
    h=1+b
    # n = E[x^b] with the transcendental exp(-zeta2 b^2+4zeta3 b^3)
    # recorded as a separate (weight two, weight three) pair below.
    n=(1+2*b)/(1+3*b)
    Iq=2*(1+2*b)-2*b+b*h/2
    Qx=n*(2*(1+3*b)-2*b+b*h*h/(2+3*b))
    Qy=n*((1+3*b)-2*b+b*h*(1+2*b)/(2+3*b))
    Ig=2*(1+2*b)-2*b+b*h/(2*(1+2*h))
    Gx=n*(3*(1+3*b)/2-2*b+b*h*(1+2*b)/((2+3*b)*(3+3*b)))
    If=b*(1-1/(1+2*h))
    Fx=n*(b-2*b*(1+2*b)/((2+3*b)*(3+3*b)))
    U=2*(1+2*b)
    V=3*(1+2*b)/2
    out=[{}for i in range(6)]
    for a in range(3):
        e=H[a]
        f,r=[H[j]for j in range(3)if j!=a]
        T=(J*h*(2*e+h*(f*f+r*r)+2*b*f*r)/(f*r)).reduce()
        cas=[(2,-1)if j==a else (0,1)for j in range(3)]
        def add(c,w,p,s=1,two=0,three=0):
            if not w:return
            key=s,description((p*phase).reduce()),two,three
            accum(out[c],key,T*w)
        for j,(f0,a0)in enumerate(cas):
            # Parent is the spectator (hard leg 2). Edges j=1,2 touch it.
            if a:
                for idx,val in enumerate((f0,a0)):
                    if j==0:add(idx,val*Iq,H[j])
                    else:
                        add(idx,val*Qx,H[j],1,-1,4)
                        add(idx+1,val*(Qy-Qx)/2,H[j],1,-1,4)
            else:
                for idx,val in enumerate((f0,a0)):
                    if j==0:
                        add(idx+1,val*Ig,H[j])
                        add(idx+3,val*If,H[j])
                    else:
                        add(idx+1,val*Gx,H[j],1,-1,4)
                        add(idx+3,val*Fx,H[j],1,-1,4)
            # Hard spectator soft recoil, E_01 times the tree hard weight.
            for p0,v0 in enumerate(cas[0]):
                for l,u in enumerate((f0,a0)):
                    add(l+p0,u*v0*U,S*H[j],2,1,0)
        if a:add(1,Iq,scale,2)
        else:
            add(2,Ig,scale,2)
            add(3,2*If,scale,2)
            add(4,-If,scale,2)
        for p0,v0 in enumerate(cas[0]):
            add(p0+1,-v0*U,S*q,2,1,0)
            for f0 in (A,B):add(p0+1,v0*V,S**2*f0,3,1,6)
    return [{u:trunc(t.reduce(),3)for u,t in row.items()if t}for row in out]

def boundary(c,alphabet):
    result={}
    for (s,U,d,e),v in terms()[c].items():
        for j,t in [(0,1),(2,d),(3,e)]:
            if not t:continue
            for n in range(4-j):
                f=v*b**(n+j)*t/(s*factorial(n))
                # zeta3 is -G(0,0,1;1), hence it uses the same t alphabet.
                L=((U,)*n,('1',)if j==2 else (),
                    (alphabet.index('0'),alphabet.index('0'),alphabet.index('1'))if j==3 else ())
                a=ring.from_dict({p:q for p,q in f.num.terms()if p[3]<=3})
                accum(result,L,Rat(-a if j==3 else a,f.den))
    return result
