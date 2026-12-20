"""Exact exhaustive cone enumeration for 4-parton singlet RV power counting.
Integrability uses cancellations before component-wise bounds on the single
soft-gluon and collinear rays. See derivations/srv3_fan.md for the proof.
"""
from itertools import combinations,permutations
from math import gcd
from functools import lru_cache
import numpy as np
import sbox3 as box
import s4v3 as four
from phase_mom3 import ROOT
import json
edges=tuple(combinations(range(4),2))
clusters=[set(x) for n in (2,3) for x in combinations(range(4),n) if not {0,1}<=set(x)]
trees=[(a,b) for a,b in combinations(clusters,2) if a<=b or not a&b]
def primitive(v):
    g=gcd(*v)
    return tuple(int(a*(1 if g==0 or next(x for x in v if x)>0 else -1)//(g or 1)) for a in v)
def cross(a,b,c):
    # all matrices are small integers, all minors have modulus < 10^4
    w=[]
    for i in range(4):
        x,y,z=[[v[j] for j in range(4) if j!=i] for v in (a,b,c)]
        det=sum(x[j]*(y[(j+1)%3]*z[(j+2)%3]-y[(j+2)%3]*z[(j+1)%3]) for j in range(3))
        w.append((-1)**i*int(det))
    return primitive(w)
def graph(tree):
    return np.array([[int(2 in e),int(3 in e),*(int(set(e)<=t) for t in tree)] for e in edges],dtype=int)
def sets(s):
    def S(i,j):return s[edges.index(tuple(sorted((i,j))))]
    t=[[x for k,x in zip(edges,s) if i not in k] for i in range(4)]
    h=[];d=[]
    for i,j in edges:
        k,l=sorted({0,1,2,3}-{i,j})
        # x_i x_j - S s_ij as polynomial in six independent invariants
        h.append([S(i,k)+S(j,k),S(i,l)+S(j,l),S(i,j)+S(k,l),S(i,k)+S(j,l),S(i,l)+S(j,k)])
        d.append([S(a,b)+S(c,e) for a in (i,j) for b in (k,l) for c in (i,j) for e in (k,l)]+[S(i,j)+S(k,l)])
    return t,h,d
def find(tree):
    s=graph(tree)
    T,H,D=sets(s)
    groups=T+H+D[:3]
    axes=list(np.eye(4,dtype=int))
    planes=set(tuple(a) for a in axes)
    for g in groups:
        planes.update(primitive(x-y) for x,y in combinations(g,2))
    planes.discard((0,0,0,0))
    candidates={v for p in combinations(sorted(planes),3) if min(v:=cross(*p))>=0 and max(v)>0}
    good=[]
    for r in sorted(candidates):
        u=[a for a in axes if a@r==0]
        for g in groups:
            a=min(g,key=lambda x:x@r)
            u.extend(x-a for x in g if x@r==a@r)
        eq=sorted(set(primitive(a) for a in u)-{(0,0,0,0)})
        if any(cross(*p)==r for p in combinations(eq,3)):
            good.append(r)
    return good

@lru_cache(None)
def tables():
    def sho(p):return np.array(list(p.monoms()),dtype=int)
    return ({k:(sho(p),d) for k,(p,d) in box.read().items()},
        {k:(np.array([m for m,c,q in num],int),d) for k,d,num in four.blocks()},
        {k:sho(p) for k,p in box.P.items()})
@lru_cache(None)
def pole(q):
    B,F,P=tables()
    T,H,D=sets(q)
    z={name:int(min(inds@q)) for name,inds in P.items()}
    assert z['D']==min(D[0]) and z['H']==min(H[-1])
    assert z['v']>=z['r']+z['u'] # easy box ratio v*w/(r*u) <=1
    a=max((sum(z[k]*i for k,i in d.items())-int(min(m@q)),k) for k,(m,d) in B.items())
    c={'s'+str(i+1)+str(j+1):x for (i,j),x in zip(edges,q)}
    c['s56']=0
    for i,t in enumerate(T):c['t'+str(i+1)]=min(t)
    for (i,j),h in zip(edges,H):c['h'+str(i+1)+str(j+1)]=min(h)
    def missing(k):
        if k.startswith('lsm1_2mh:'):
            s,t,v,w=k.split(':')[1].split(',')
            return max(0,c[t]-c[v]-c[w])
        return 0
    b=max((sum(c[k]*i for k,i in d.items())-int(min(m@q))+missing(k),k) for k,(m,d) in F.items())
    return a,b
def analyze():
    out=[];summary={}
    for t in trees:
        edgeset=[sorted(a) for a in t]
        for r in find(t):
            w=tuple(map(int,graph(t)@r))
            u=sum(r[:2]);c=sum(r[2+i] for i,k in enumerate(t) if len(k)==2)
            h=sum(r[2+i] for i,k in enumerate(t) if len(k)==3)
            label=f'{u}soft_{c}pair_{h}triple'
            assert max(r)==1
            if u==1 and c==1:
                assert all(2+r[1] not in k for i,k in enumerate(t) if r[2+i])
            vol=2*u+c+2*h
            B=[];F=[];qsoft=[]
            for perm in permutations(range(4)):
                q=tuple(w[edges.index(tuple(sorted((perm[i],perm[j]))))] for i,j in edges)
                a,b=pole(q)
                B.append(a[0]);F.append(b[0])
                if u==1 and not c+h and perm.index(2+r[1])<2:qsoft.append(a[0])
            # Gram powers for the actual real momenta must not be bounded
            # by their generic valuations. They are handled by a separate
            # Holder estimate using the phase-space measure (see note).
            if qsoft:assert max(qsoft)<=1
            record=dict(volume=vol,B=max(B),F=max(F),B_soft_quark=max(qsoft,default=None))
            if vol>2 or h or u+c>1:assert max(B+F)<=vol
            if label in summary:assert summary[label]==record
            summary[label]=record
            out.append(dict(tree=edgeset,ray=r,s=w,kind=label))
    return dict(order='energy of 2,3; angle-squared ratios of clusters. Hard 0,1. Zero-based.',
        scope='Raw generic pole bounds. Single soft/collinear improvements and Gram removability use the arguments in srv3_fan.md.',
        types=summary,records=out)
if __name__=='__main__':
    report=analyze()
    print(len(report['records']),report['types'])
    (ROOT/'results/srv3_fan.json').write_text(json.dumps(report,indent=2)+'\n')
