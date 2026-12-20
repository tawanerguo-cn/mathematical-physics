"""PS support of the complete spin-contracted scalar kernel at z=1/2."""
from v20ab_rrfan import F,pareto,standard,det,order,refine,dot,ROOT
from itertools import product
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from math import prod
import json,numpy as np
DEST=ROOT/'build/v20ab_pspol'
@lru_cache(None)
def weights(bits):
    one=F(((0,)*4,))
    (w,ow),(v,ov),(t,s),(x,y)=[(one,F((r,))) if b else (F((r,)),one) for r,b in zip(standard(4),bits)]
    g=w*v;d=ow+w*ov
    R=s+t*d
    W=w+ow*ov;B=ow;C=ov
    D=s+t*B
    S=s*R;u=t*t*g
    X=S/D;alpha=t*X*W
    beta=t*(B*(s+t*R)+s*s*g)/D
    delta=t*t*S*C*B/D**2
    a=(g*D+s*C)/D;b=(B+s*g)/D
    M=w+v
    atoms=dict(g=g,t=t,s=s,l=x,h=y,d=d,R=R,D=D,u=u,k=one,m=g,M=M,A0=W,
               a=a,b=b,A=X*W,X=X,S=S)
    rates={};extra={};allvars=list(atoms.values())
    for k,l,h in [('qp',x,y),('gp',y,x)]:
        c=beta+l*alpha
        E=t*g+h*X*W
        V=t*b+l*X
        md=t*g+b+l*X*W
        mD=t*md
        mE=mD+h*X*(t*W+D)
        dD=u*V;dE=t*E
        D0=u+l*alpha
        E1=t*b+h*X
        cs=dD+h*alpha*mD+h*S*D0
        co=u*u+u*c+beta*beta+(l*alpha)**2+l*delta+h*alpha*mD+h*S*t*b
        for name,z in dict(E=E,V=V,md=md,me=mE).items():
            atoms[k+name]=z;allvars.append(z)
        allvars.append(co)
        rates.update({k+'L24':(t*a)**2/dE,k+'L26':(t*b)**2/dD,k+'D':dD/mD**2,k+'E':dE/mE**2,
                      k+'opposite':dD*dE/co**2})
        extra.update({k+'J4161':co,k+'S4':mE**(5 if k=='qp' else 1),k+'S6':mD**(7 if k=='qp' else 5)})
        if k=='gp':
            allvars.extend([D0,E1,cs])
            rates.update({k+'L23':D0**2/dD,k+'L27':E1**2/dE,k+'same':dD*dE/cs**2})
            atoms['cs']=cs/t
            extra.update({k+'J3141':cs,k+'J3142':cs**2/(mD+cs*mE/dE),k+'J3241':cs**2/(mE+mD*dE/cs)})
    pre=g*d*S**2/(t**4*X**6*D**3*M**8)
    return atoms,allvars,rates,extra,pre
def support(bits):
    atoms,allvars,rates,extra,pre=weights(bits)
    groups=sorted({p for f in allvars for p in [f.num,f.den] if len(p)>1},key=lambda v:(len(v),v))
    return groups
def refineall(groups):
    out=[standard(4)]
    for p in groups:out=[t for m in out for t in refine(p,m)]
    return out
@lru_cache(None)
def charts1(bits):
    atoms,allvars,rates,extra,pre=weights(bits)
    groups=support(bits)
    cones=refineall(groups)
    if len(cones)>6:
        rng=np.random.default_rng(2431)
        def score(cones):return len(cones),max(sum(a) for M in cones for a in M),sum(sum(a)**2 for M in cones for a in M)
        for _ in range(100):
            rng.shuffle(groups)
            cand=refineall(groups)
            if score(cand)<score(cones):cones=cand
    assert sum(Fraction(det(m),prod(sum(i) for i in m)) for m in cones)==1
    ans=[]
    for M in cones:
        vals={k:[f.val(v) for v in M] for k,f in rates.items()}
        for k,v in vals.items():
            if 'L' not in k:assert min(v)>=0
        ans.append(dict(M=M,mass=[atoms['u'].val(v) for v in M],rates=vals))
    return ans
def charts():
    for b in product([0,1],repeat=4):
        for e in charts1(b):yield b,e

if __name__=='__main__':
    for b in product([0,1],repeat=4):
        v=charts1(b)
        print(b,len(support(b)),len(v),max(sum(y) for e in v for y in e['M']))
    print(sum(1 for _ in charts()))
