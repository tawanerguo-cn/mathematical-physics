"""Direct primary and non-Abelian q g q' qbar' jet numerators from the CDR gamma traces."""
from collections import defaultdict,Counter
from functools import lru_cache
from pathlib import Path
import json
from flint import fmpq as Q,fmpq_mpoly_ctx
import cdrq5
R=fmpq_mpoly_ctx.get(('x','y','t','r','e','U','V','W','P','S','R','T','Z'))
x,y,t,r,e,U,V,W,P,S,F,T,Z=R.gens()
# P=s_g34, Z=s_g4, F=s_q3. Variables U,V,W,P,S satisfy S=U+V+P-W.
ROOT=Path(__file__).resolve().parents[1]
def new():return R.constant(0)
@lru_cache(None)
def raw():
    z=(x,F,V-F-W,U,t*r,t*(1-r),y,W,T,Z)
    out=defaultdict(new)
    for masks,d,col,p in cdrq5.blocks():
        c=sum(int(i&2==0) for i in masks)
        if c<3:continue
        n=new()
        for m,v in p.terms():
            k=sum(int(m[i])for i in [1,2,3,7,8,9])
            if c-k<3:continue
            assert c-k==3
            w=R.constant(v)
            for i,j in enumerate(m):
                if j:w*=z[i]**int(j)
            n+=w
        if n:out[col,masks]+=n*(4-2*e)**d/8
    return {a:q for a,q in out.items() if q}
def summands(col):
    for (k,d),f in raw().items():
        if k!=col:continue
        yield d,f

def sub(g,**v):
    tab={str(x):x for x in R.gens()}
    return g.compose(*(v.get(k,h)for k,h in tab.items()))
def group(d):
    if not 28 in d:return 'A'
    if d.count(28)==2:return 'S2'
    if 13 in d:return 'VP'
    return 'UP'

def ledger(col,cat):
    # Fold Q<->Qbar before the measurement, valid after summing both choices.
    table=defaultdict(new)
    for d,f in summands(col):
        if group(d)!=cat:continue
        if 24 in d and 20 not in d:
            d=tuple(sorted(20 if i==24 else i for i in d))
            f=sub(f,r=1-r,R=V-W-F,T=Z,Z=T)
        if cat=='A':f=sub(f,Z=S-U-V-T)
        elif cat=='VP':f=sub(f,U=S+W-V-P,Z=P-W-T)
        elif cat=='UP':f=sub(f,V=S+W-U-P,Z=P-W-T)
        else:f=sub(f,V=S+W-U-P)
        table[d]+=f
    # Return the angular and total powers, with x,y,r coefficient polynomials.
    out=defaultdict(new)
    for d,f in table.items():
        den=tuple(d.count(j) for j in (17,13,12,28,29,100,20,24))
        h=t**(2-d.count(14))*y**(2-d.count(18))*(y+t)**(2-d.count(30))
        for powers,v in f.terms():
            m=tuple(map(int,powers))
            k=tuple(a-b for a,b in zip(m[5:],den))
            out[k]+=h*R.from_dict({m[:5]+(0,)*8:v})
    D=sub((t*y*(y+t))**2,t=1-x-y)
    ans={}
    for k,f in out.items():
        g=sub(f,t=1-x-y)
        if g:
            z=g.gcd(D)
            ans[k]=g//z,D//z
    return ans

if __name__=='__main__':
    for cat in ['A','VP','UP']:
        d=ledger(1,cat)
        print(cat,len(d),Counter(tuple(min(i,0) for i in k)for k in d))
        print(Counter(str(q.factor()) for p,q in d.values()))
