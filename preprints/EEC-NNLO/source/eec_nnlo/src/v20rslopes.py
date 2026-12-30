"""The EEC Mellin rays moving to the right have simple exponents."""
from v20a3 import directions,degrees,results
from v20mfan import base,supp
from itertools import combinations
from collections import Counter,defaultdict
import json,numpy as np
def inspect(cut):
    count=Counter();multiplicity=Counter();rays=Counter();co=[]
    j=1+(cut=='RR')
    for g,((e,M,V),(L,S))in enumerate(zip(directions(cut),degrees(cut),strict=True)):
        a=defaultdict(list)
        for i,(v,l,s)in enumerate(zip(V,L,S,strict=True)):
            if v[j]<=0:continue
            w=v[j];assert s%w==0 and l%w==0
            a[s//w].append(i)
            rays[s//w,w]+=1
        count[tuple(sorted((m,len(r))for m,r in a.items()))]+=1
        if not any(len(u)>1 for u in a.values()):continue
        P=base(cut,e,M)
        T=[np.array(V,dtype=np.int64)@np.array(supp(p),dtype=np.int64).T for p in P]
        T=[U==U.min(1)[:,None]for U in T]
        for m,inds in a.items():
            for u,v in combinations(inds,2):
                if all(np.any(B[u]&B[v])for B in T):
                    F=[B[:,B[u]&B[v]].all(1)for B in T]
                    face=np.flatnonzero(np.stack(F).all(0)).tolist()
                    key=tuple(sorted((S[i]//V[i][j] if V[i][j]>0 else 0)for i in face))
                    multiplicity[m,key]+=1
                    co.append((g,m,u,v,face,key))
    return rays,multiplicity,co,count

def annihilator():
    from v20vseries import archive,Q,Poly
    work=defaultdict(Poly)
    a=archive();count=0
    for (p,c),data in a.items():
        for w,j,f in data:
            count+=1
            for q,k in enumerate((1,-6,11,-6)):
                h=3-q
                if p+q>0 or h and w[-h:]!=(0,)*h:continue
                work[p+q,c,w[:len(w)-h],j]+=f*Q(k,2**h)
    left={k:v for k,v in work.items()if v}
    if left:print('unexpected',len(left),list(left)[:3])
    assert not left
    return dict(sources=count,rows=len(work),remainder=0)

def check_tree(cut):
    from v20sector import Pull
    R,P,Fb,N=inspect(cut)
    assert cut in ('RR','UV')and all(k in (1,2,3)and w==1 for k,w in R)
    if cut=='UV':assert not Fb and (3,1)not in R
    axis=1+(cut=='RR')
    stats={}
    for g,m,u,v,face,key in Fb:
        e,M,V=directions(cut)[g]
        L,S=degrees(cut)[g]
        A=np.array(V,dtype=np.int64)
        other=[j for j in face if j not in (u,v)]
        assert m==2 and key in ((1,2,2,3),(0,1,2,2,3))
        assert all(S[j]==0 for j in other if V[j][axis]==0)
        assert np.array_equal(A[u]+A[v],A[other].sum(0))
        if g not in stats:
            order=sorted(range(len(V)),key=lambda i:bool(V[i][axis]>0 and S[i]==2))
            T=Pull(A[order],base(cut,e,M))
            # Recheck the triangulation using its actual maximal simplices.
            w=A[order,axis]
            assert max(w)==1
            masks={i:sum(1<<k for k,j in enumerate(order) if w[k]>0 and S[j]==i)for i in (1,2,3)}
            terms=0
            for K in T.cones():
                terms+=1
                h=sum(1<<i for i in K)
                assert all((h&b).bit_count()<=1 for b in masks.values())
            stats[g]=terms
    return dict(families=sum(N.values()),directions={str(m):v for(m,w),v in R.items()},
                shared_face_counts={str(k):v for k,v in P.items()},intersections=Fb,
                simplices_reordered=stats)

def save():
    out=dict(RR=check_tree('RR'),UV=check_tree('UV'),VV=annihilator())
    rays,mul,co,cnt=inspect('RV')
    assert len(co)==73 and all(m==2 and 1 in key and 3 in key for g,m,u,v,face,key in co)
    out['RV']=dict(directions={str(k):v for k,v in rays.items()},shared=len(co),certificate='v20rmvsimple.json')
    (results/'v20rslopes.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('shared',len(out['RR']['intersections']),len(co),'reordered RR simplices',sum(out['RR']['simplices_reordered'].values()),out['VV'])
    return out
if __name__=='__main__':save()
