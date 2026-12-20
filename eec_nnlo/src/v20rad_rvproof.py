"""The two nontrivial angular scales of the massless four-body RV cut."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20input import getlines,results
from fractions import Fraction as F
from collections import Counter
from itertools import combinations
from hashlib import sha256
import json
W=F(4,9);P=F(11,40);V=F(2,3);Z=F(1,60)
def inequalities():
    slack={}
    def pos(k,v):
        assert v>0,(k,v)
        slack[k]=str(v)
    X=1+W**2;Y=(1+W)**2
    pos('real_part_cone',1-2*W)
    pos('pair_gap',(1-W)**2-W**2/V)
    pos('complex_B1',1-P*Y)
    pos('complex_C',1-P*X)
    pos('eta',1-V/4)
    for q,B,label in [(P,1-P*X,'complex'),(F(1),1-W**2/4,'real')]:
        e=B-V*(1+q*X)/4
        d=q*(W**2+V*Y)/(4-V)
        pos(label+'_Cprime',e)
        pos(label+'_Cprime_minus_A',e-d)
    def g(q):return q/((1+X*q)*(1+Y*q))
    bound={'complex_rho':W**2*(1-P*X)*g(P),
           'real_rho':W**2*(1-W**2)*min(g(P),g(1)),
           'outer_hard':W**2*min(g(P),g(1)),
           'outer_lambda':W**2/(6+8*W**2)}
    for k,v in bound.items():pos(k,v-Z)
    return dict(cut='RV',W=str(W),rho_squared=str(P),V=str(V),radius=str(Z),
                bounds={k:str(v)for k,v in bound.items()},decimal={k:float(v)for k,v in bound.items()},slack=slack)
def side(H):
    if len(H)<2:return 0
    return H[0]^H[-1]
def check(M,r):
    J=12^r
    assert M[0]==0 and M[-1].bit_count()>=2
    assert all(a&b==a and a!=b for a,b in zip(M,M[1:]))
    L=tuple(k for k in M if not k&r)
    R=tuple(k for k in M if k&r)
    if side(R).bit_count()>=2:
        assert side(L).bit_count()<2
        L,R=tuple(reversed(R)),tuple(reversed(L))
    assert side(R).bit_count()<2
    # Every internal chord in the near side is contained in every extension across r.
    for i,j in combinations(range(len(L)),2):
        U=L[i]^L[j]
        for v in R:assert (L[i]^v)&U==U
    if R:assert any(((l^v)^r)!=0 for l in L for v in R)
    typ='cross'if R else 'internal'
    if side(L).bit_count()<2:return typ+'-zero'
    if not side(L)&J:return typ+'-01'
    if not any(a^b==3 for a,b in combinations(L,2)):
        assert all((a^b)&J for a,b in combinations(L,2)if (a^b).bit_count()>=2)
        return typ+'-regular'
    assert side(L)==3|J
    # Identify the isolated endpoint D and the two extremal nodes of its complement.
    if L[0]^L[1]==J:S=L
    else:S=tuple(reversed(L))
    assert S[0]^S[1]==J and S[1]^S[-1]==3 and S[0]^S[-1]==3|J
    if R:
        assert len(R)==1
        if S==L:
            assert S[1]^R[0]==3|r
            assert S[0]^R[0]==15
        else:
            assert S[0]^R[0]==r
            assert S[-1]^R[0]==15
    return typ+'-split'
def audit():
    counts=Counter();basis=set();rows=0;records=[]
    for i,(E,M,Y)in enumerate(getlines('RV')):
        assert all(2<=m.bit_count()<=3 for m in E)
        ty=[check(M,1<<j)for j in (2,3)]
        counts.update(ty)
        rows+=len(Y);basis.add(tuple(M))
        records.append([i,E,M,ty])
    assert len(records)==1016 and rows==10002
    return dict(groups=len(records),routes=rows,chains=len(basis),partitions=sum(counts.values()),
                kinds=dict(counts),input_sha256=sha256((results/'v20_RV.jsonl.gz').read_bytes()).hexdigest(),
                rows=records)
if __name__=='__main__':
    q=inequalities();print(q,flush=True)
    q.update(audit())
    print(q['kinds'],q['chains'],flush=True)
    (results/'v20rad_RV.json').write_text(json.dumps(q,indent=1)+'\n',encoding='utf8')

