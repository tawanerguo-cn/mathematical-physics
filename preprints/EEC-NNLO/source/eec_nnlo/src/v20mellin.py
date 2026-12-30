"""EEC Mellin-space blocks and their analytic inverse. The fixed z result
does not require integration of a Mellin-Barnes contour. b=-epsilon.
"""
from v20horn import Block,Cone,add,prod,comb,fall,Q,Poly,rational,multiply,total_multi,atoms
from v20kernel import results,ROOT,getlines,family,Family,subdiv
from v20mfan import one
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product
import numpy as np
from mpmath import mp
import json
def specialize(f):
    """Set K to T+xV. Only do this on a fresh instance."""
    for k,p in list(f.s[3].items()):
        f.s[3][k]=one(p)
        if not f.s[3][k]:raise ArithmeticError('empty K source')
    f.P[3]=f.s[3][f.zero]
    return f
@lru_cache(None)
def directions(cut):
    return list(getlines('M'+cut))
def mfamily(cut,idx):
    f=specialize(family(cut,idx))
    e,m,v=directions(cut)[idx]
    assert f.e==tuple(e) and f.M==tuple(m)
    return f,np.array(v,dtype=int)
def geom(f,V):
    # All v20 polynomials here are z independent. Cone.z is unused.
    A=Cone(f,V,Q(1,2))
    w=tuple(map(int,V[:,2 if f.cut=='RR' else 1]))
    assert any(w) and max(w)*min(w)>=0
    return A,w
def stream(cut,idx,colour=None,sector_ids=None,term_ids=None):
    f,V=mfamily(cut,idx);r=subdiv(V,f.P)
    if sector_ids is None:sector_ids=range(len(r))
    for j in sector_ids:
        A,w=geom(f,V[r[j]])
        for k,row in enumerate(f.expanded(colour)):
            if term_ids is None or k in term_ids:yield j,k,A.block(row),w
def contract(B,N):
    """Total-degree truncation as an exact rational b-polynomial dictionary.
    Pochhammer weights included. Mass powers and the Gamma prefactor are outside.
    """
    null=(0,)*B.dim
    nums=defaultdict(Q)
    for r,u in B.exponents():nums[r,null]+=u
    parts=[];weights=[]
    for j,A in atoms(B,False):
        powers=[{(null,null):Q(1)}];w=[Poly([1])]
        for i in range(N):
            powers.append(multiply(powers[-1],A))
            w.append(w[-1]*Poly([B.power[j]+i,B.rate[j]])/(i+1))
        parts.append(powers);weights.append(w)
    out=defaultdict(Poly)
    for multi in total_multi(N,len(parts)):
        L=nums
        for i,k in enumerate(multi):
            if k:L=multiply(L,parts[i][k])
        p=B.factor*prod(weights[i][k]for i,k in enumerate(multi))
        for (r,m),v in L.items():
            assert not any(m)
            out[add(B.a,r)]+=p*v
    return {k:v for k,v in out.items()if v}
def gamma_scale(B,b):
    j=3 if B.cut=='UV'else 4
    h=1+b;eta=3+2*b;d=3+j*b
    G=mp.exp(-(j-1)*mp.euler*b)*mp.gamma(eta)/(h*mp.gamma(h)*mp.gamma(d))
    G*=mp.cospi(b) if B.cut=='RV' else mp.mpf('0.5')
    return G/prod(mp.mpf(str(t))**(a+s*b) for t,a,s in zip(B.mass,B.power,B.rate))
def scalar(q,b):return mp.polyval([mp.mpf(str(t))for t in reversed(q.coeffs())],b)
def moment_term(a,S,w,alpha,b):
    return 1/prod(p+s*b-(2+b-alpha)*k for p,s,k in zip(a,S,w))
def moment(B,w,N,alpha,b):
    d=3+(3 if B.cut=='UV'else 4)*b
    A=contract(B,N)
    return gamma_scale(B,b)*mp.beta(2+b-alpha,d)*mp.fsum(scalar(q,b)*moment_term(p,B.slope,w,alpha,b)for p,q in A.items())
def cone_beta(t,d,r,sign):
    """Inverse for 1/(t-lambda), lambda=2+b-alpha. Sign locates
    the contour relative to the pole. Formula analytically continues in t.
    """
    if sign>0:
        if r<=1:return r**t*mp.beta(t,d)
        # Continue the lower incomplete Beta by its convergent Gauss series.
        return mp.hyp2f1(t,1-d,t+1,1/r)/t
    if r<=1:return mp.zero
    return -r**t*mp.betainc(d,t,0,1-1/r)
def residue_weights(a,S,w,b):
    """Partial fraction coefficients. Coincident affine poles stay confluent."""
    assert max(w)*min(w)>=0 and any(w)
    scale=1
    counts=Counter()
    for p,s,k in zip(a,S,w):
        if not k:scale/=p+s*b
        else:
            scale/=mp.mpf(k)
            counts[Q(p,k),Q(s,k)]+=1
    roots={k:mp.mpf(str(k[0]))+b*mp.mpf(str(k[1])) for k in counts}
    for k,p in counts.items():
        t=roots[k];d=[scale]+[mp.zero]*(p-1)
        for other,n in counts.items():
            if other==k:continue
            s=roots[other]-t
            if s==0:raise ArithmeticError('coalescing roots; use a generic b or expansion')
            u=[(-1)**i*comb(n+i-1,i)/s**(n+i) for i in range(p)]
            d=[mp.fsum(d[j]*u[i-j] for j in range(i+1))for i in range(p)]
        for j,c in enumerate(d):
            if c:yield t,p-j,c
def inv_term(a,S,w,b,r,d,primitive=None):
    sign=1 if max(w)>0 else -1
    if sign<0 and r<=1:return mp.zero
    def f(t):return cone_beta(t,d,r,sign)
    if primitive is None:
        def primitive(t,k):
            if k==1:return f(t)
            return (-1)**(k-1)*mp.diff(f,t,k-1)/mp.factorial(k-1)
    return mp.fsum(c*primitive(t,k)for t,k,c in residue_weights(a,S,w,b))
def inv(B,w,N,z,b,coeffs=None):
    z=mp.mpf(str(z));r=z/(1-z)
    d=3+(3 if B.cut=='UV'else 4)*b
    if coeffs is None:coeffs=contract(B,N)
    sign=1 if max(w)>0 else -1
    if sign<0 and r<=1:return mp.zero
    @lru_cache(None)
    def prim(t,k):
        def f(t):return cone_beta(t,d,r,sign)
        return f(t) if k==1 else (-1)**(k-1)*mp.diff(f,t,k-1)/mp.factorial(k-1)
    s=mp.fsum(scalar(p,b)*inv_term(a,B.slope,w,b,r,d,prim) for a,p in coeffs.items())
    return gamma_scale(B,b)*(z*(1-z))**b*z**(-3-2*b)*s
