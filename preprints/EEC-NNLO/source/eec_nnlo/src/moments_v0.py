"""Primary-secondary small-angle projection and delta(z) coefficient."""
import sympy as s
from moments_contact import Q,Z,T,U,V,nu,ROOT,ss,inclusive,trunc,beta0
from moments_gpl import shuffle
from moments_exact import at_one,finite
from moments_pslp import h
from functools import lru_cache
from collections import defaultdict
import json
# Extend MZV table through weight 5 (Euler reduction and duality).
finite.update({(0,0,0,0,1):-V,(0,0,0,1,1):2*V-Z*T,
               (0,0,1,0,1):3*Z*T-11*V/2,(0,1,0,0,1):9*V/2-2*Z*T,():s.Integer(1)})
for w,v in list(finite.items()):
    if len(w)==5:finite[tuple(1-k for k in w[::-1])]=-v

@lru_cache(None)
def coeff(w,n,j=0):
    if n<0 or j>len(w):return 0
    if n==0:return 1/s.factorial(j) if all(k==0 for k in w) and j==len(w) else 0
    if not w:return 0
    rhs=coeff(w[1:],n,j) if w[0]==0 else -sum(coeff(w[1:],k,j) for k in range(n))
    return (rhs-(j+1)*coeff(w,n,j+1))/s.Integer(n)

@lru_cache(None)
def M(n,w):
    if n==0:return at_one((0,)+w)
    if not w:return 1/s.Integer(n)
    c=coeff(w,-n)
    if w[0]==0:
        return (at_one(w)-c-M(n,w[1:]))/s.Integer(n)
    upper=s.sign(n)*sum(M(k+1,w[1:]) for k in range(min(n,0),max(n,0)))
    return (-c-upper)/s.Integer(n)

def rcoeffs():
    data=json.loads((ROOT/'data/moments_pslp.json').read_text())
    out=[]
    for i,x in enumerate(data):
        r=s.sympify(x,locals={'nu':nu,'h':h})
        if i>=2:r=s.cancel(r/(h*(1-h)))
        p,q=s.fraction(r)
        d=s.Poly(q,h)
        assert len(d.terms())==1
        m=d.degree()
        res=trunc(p*s.series(1/d.LC(),nu,0,4).removeO(),3)
        out.append([(int(k),int(j)-m,c) for (k,j),c in s.Poly(res,nu,h).terms()])
    return out

def ps():
    W=[{(1,):-1}]
    for j in range(3):
        nxt={(1,):-3} if j==0 else {}
        for w,c in W[-1].items():
            nxt[(0,)+w]=-3*c
            nxt[(1,)+w]=c
        W.append(nxt)
    H=[{():1},{},{(1,0):1,(0,0):-1},{(1,0,0):2,(0,0,0):-2,():2*T}]
    # derivative h(1-h) dH/dh = -nu^2 L - nu^3 L^2
    D=[{},{},{(0,):-1},{(0,0):-2}]
    vals=[0]*4
    for i,R in enumerate(rcoeffs()):
        for n,j,c in R:
            for m,U in enumerate(W if i%2 else [{():1}]):
                if n+m>3:break
                for u,t in U.items():
                    for k in range(4-n-m):
                        def add(poly,pow,shift,scale):
                            for w,b in poly.items():
                                for w1,mu in shuffle(u,w).items():
                                    vals[n+m+pow]+=c*t*b*mu*scale*M(j+1+shift,w1)
                        if i<2:add(H[k],k,0,1)
                        else:
                            add(D[k],k,0,1)
                            if n+m+k<3:
                                add(H[k],k+1,0,-1)
                                add(H[k],k+1,1,1)
    return trunc(sum(v*nu**(j-1) for j,v in enumerate(vals))*beta0(2,1,3),2)

def calculate():
    from endpoints import total,v0,small,CF,F
    from moments import open_fp
    P=ps()
    S,G=ss()
    H=inclusive()
    W=s.expand(H-(P+S)/nu+G/nu**2)
    print("inclusive",H)
    print("PS",P)
    print("SS",S,G)
    print("FP(1-z)",W)
    def phys(M):
        r,f,d=[M.expand().coeff(nu,j) for j in [-1,0,1]]
        return [r,s.expand(Q(2,3)*(f-Q(5,3)*r)),s.expand(Q(4,9)*(2*d-Q(10,3)*f+(Q(25,9)-2*Z)*r))]
    L=s.symbols('L')
    lp=phys((P+S+G*L)*(1+nu*L+nu**2*L**2/2))
    out=[]
    obj=dict(inclusive=str(H),ps=str(P),ss_const=str(S),ss_log=str(G),bulk_fp_series=str(W))
    for i in range(3):
        def color(e):return s.expand(e).coeff(CF,1).coeff(F,i)
        n=i+1
        d0=s.expand(color(total(n))/2-phys(W)[i])
        err=s.expand(lp[i]-sum(color(c)*L**k for k,c in enumerate(small(n))))
        print(n,'lp',lp[i],'err',err)
        print(n,'delta',d0,d0.evalf(24))
        if n<=2:print('v0_error',s.expand(d0-color(v0(n))))
        out.append(dict(order=n,delta=str(d0),delta_decimal=str(d0.evalf(40)),small=str(lp[i]),lp_error=str(err)))
        assert err==0
        if n<=2:assert s.expand(d0-color(v0(n)))==0
    assert W.coeff(nu,-2)==0
    obj["leading_nf"]=out
    (ROOT/'results/moments_v0.json').write_text(json.dumps(obj,indent=2))
if __name__=='__main__':
    calculate()
