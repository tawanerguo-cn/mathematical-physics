"""Four dimensional angular reduction of all Abelian primary RR pair classes.

PS includes the two primary quarks and the gluon. S denotes (Q-K)^2,
A,B the invariant products 2a.K and 2b.K with a,b the mapped massless
momenta. No 1/u, colour, measurement, coupling or phase weights here.
"""
from v20ab_sphere import Sphere,traces,TAU
from collections import defaultdict
from functools import lru_cache
from itertools import product

def mul(a,b):
    out=defaultdict(int)
    for (i,j),p in a.items():
        for (k,l),q in b.items():
            out[i+k,j+l]+=p*q
    return dict(out)
def poly(a,b=0,c=0):
    p={(0,0):a,(1,0):b,(0,1):c}
    return {k:v for k,v in p.items() if not (type(v) is int and v==0)}
def add(*args):
    out=defaultdict(int)
    for a in args:
        for k,v in a.items():out[k]+=v
    return dict(out)
def scale(a,c):return {k:c*v for k,v in a.items()}
def square(a):return mul(a,a)
def sub(a,b):return add(a,scale(b,-1))

def born(S,A,B,u):
    a,b=A+u,B+u
    h=4*(a+b)**2*(a*b-u)/(a*b)**2+8*(((1+u)*S+u)/(a*b)-1)
    return [h+8*S/(a*b),-16*(1/a**2-u/(a*b)),32/(a*b),-16*(1/b**2-u/(a*b)),0]

def mixed(S,A,B,u,x,g,sqrt,log,raw=False):
    # m=(1-lambda)a, c=lambda(1-t)a+t*b+d_perp, r=Q-K-m-c.
    # v=2c.K, w=v-lambda*A-(B-lambda*A)t, d_perp.K=w/2.
    l=1-x if g else x
    h=1-l
    d=A*B-u*S
    c=B+l*A
    y=S*h
    lines={
        2:(1,(0,y,0),True),
        3:((2,(u,0,1),False) if g else (0,(u+h*A,0,0),False)),
        4:(3,(u+h*A,y,1),False),
        5:((1,(y,-y,0),True) if g else (0,(S*l,0,0),False)),
        6:(2,(u+c,0,-1),False),
        7:((3,(u+c+h*A+y,-y,-1),False) if g else (0,(u+c+S*l,0,0),False))
    }
    sphere=Sphere(lines,(S*0+1/2,c/2),(S*0+1/4,(B-l*A)/4,c*c/4-u*S*l),sqrt,log)
    m=poly(h*A/2);r=poly(c/2,0,-.5);v=poly(0,0,.5)
    t=poly(0,y/2);tbar=poly(y/2,-y/2);constant=poly(S*l/2)
    dots=([constant,t,tbar,v,r,m] if g else [tbar,t,constant,m,r,v])+[poly(u)]
    w=poly(-l*A,l*A-B,1)
    # n_i projected on n.a,n.b and a unit normal to a,b,K.
    pc=add(poly(l,-l),scale(w,B/(2*d)))
    qc=add(poly(0,1),scale(w,A/(2*d)))
    m=(poly(h),{},0)
    r=(sub(poly(l),pc),sub(poly(1),qc),-1)
    v=(pc,qc,1)
    legs=[v,r,m] if g else [m,r,v]
    pol=[]
    for i,j in TAU:
        a,b,f=legs[i];c1,e,g1=legs[j]
        out=[mul(a,c1),add(mul(a,e),mul(b,c1)),mul(b,e),
             scale(sub({(1,0):l,(2,0):-l},scale(square(w),1/(4*d))),f*g1)]
        pol.append(out)
    if raw:return sphere,dots,pol
    @lru_cache(None)
    def mon(m):
        if not m:return {(0,0):1}
        return mul(mon(m[:-1]),dots[m[-1]])
    ans=[0]*5
    for den,terms in traces().items():
        P=[defaultdict(int) for i in range(7)]
        for ms,j,t in terms:
            for e,k in mon(ms).items():
                P[max(0,j-1)][e]+=(t if j==0 else -t)*k
        def moment(p,i=0,j=0):
            return sum(k*sphere.get(den,a+i,b+j) for (a,b),k in p.items())
        ans[0]+=moment(P[0])
        for p,h in zip(P[1:],pol):
            if not p:continue
            e={k:moment(p,*k) for k in set().union(*h)}
            for i,b in enumerate(h,1):
                ans[i]+=sum(z*e[k] for k,z in b.items())
    # H(-g)-H(nn), multiplying [1,(n.a)^2,(n.a)(n.b),(n.b)^2,S*n_perp^2].
    return ans

def op(S,A,B,u,x,sqrt,log):
    b=born(S,A,B,u)
    q=mixed(S,A,B,u,x,False,sqrt,log)
    g=mixed(S,A,B,u,x,True,sqrt,log)
    h=1-x
    aq=(-2*h+h*h/2)/x
    # Finite relative cut from x_g t_g versus (1-x_q) t_q on collinear faces.
    ps=[h*h*S/2*r + x*x*S/4*s -(aq+1/2)*t for r,s,t in zip(q,g,b)]
    ss=[h*S/2*r - aq*t for r,t in zip(q,b)]
    return ps,ss
