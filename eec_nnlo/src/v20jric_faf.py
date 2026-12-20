"""Direct FAf leading residues for both squared-mass families, no IBP or DE."""
from fractions import Fraction as Q
from math import factorial as fac
from v20jet4 import series
from v20input import results
import json

def beta(m,n):
    assert min(m,n)>0
    return Q(fac(m-1)*fac(n-1),fac(m+n-1))

def direct(legs,n,J,X,D):
    g=legs==(0,1,2,3)
    d={(0,1):n-1-sum(D)}
    d.update(zip(((0,2),(0,3),(1,2),(1,3),(2,3)),D))
    m=[X[i]+int(i<2)-sum(t for p,t in d.items()if i in p)for i in legs]
    a=[d[tuple(u for u in legs[:3]if u!=i)] for i in legs[:3]]
    k=[d[tuple(sorted((i,legs[3])))] for i in legs[:3]]
    A=sum(a);alpha=A+sum(m[:3])-len(J);be=1+sum(k)+m[3]
    assert A>=-1 and alpha>=0 and be>=n-A and min(m[:3]+k)>=0
    assert min(a)>=-2
    if A>0:return Q(0)
    ans=0
    for r in range(3):
        i,j=[u for u in range(3) if u!=r]
        if min(a[i],a[j])<0 and max(a[i],a[j])<0:assert a[i]==a[j]==-1
        if (a[i],a[j])!=(-1,-1) or m[r]+k[r]:continue
        l=m[i]+k[i];w=m[j]+k[j]
        B=beta(1+l,1+w)
        delta=-(k[i]+k[j])*(1+k[i]+k[j])*B
        if k[i]:delta+=k[i]**2*beta(l,1+w)
        if k[j]:delta+=k[j]**2*beta(1+l,w)
        S=beta(1+alpha,be-n+1)
        slope=(1,1,-2) if g else (1,1,1)
        double=(Q(1,slope[i])+Q(1,slope[j]))/2
        if A==0:v=B*S
        else:v=delta*S-B*n*beta(alpha+2,be-n)
        ans+=v*double*Q(1,-1 if g else 2)
    return 8*ans

def audit():
    ref=json.loads((results/'v20jetsquare_answer.json').read_text(encoding='utf8'))
    out={}
    for i,(I,J,T) in enumerate(series()):
        if i not in (48,49,103,104):continue
        legs=(0,1,2,3) if I[0]==7 else (0,2,3,1)
        data=[(b,Q(p,q)*direct(legs,I.count(15),J,X,D)) for c,b,X,D,p,q in T if c==4]
        val=sum(x for b,x in data if not b)
        expected=Q(ref['by_group_b'][str(i)]['4'][1])
        print(i,len(data),val,expected,flush=True)
        out[i]=dict(rows=len(data),active_at_b0=sum(not b and bool(x) for b,x in data),direct=str(val),original=str(expected))
    assert all(x['direct']==x['original']for x in out.values())
    (results/'v20jric_faf.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':audit()
