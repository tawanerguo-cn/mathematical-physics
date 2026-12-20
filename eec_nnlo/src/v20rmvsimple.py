"""Exact RV Mellin certificate. A pulling order separates every same-slope pair."""
from collections import Counter
from itertools import combinations
from math import gcd
import json,sys
import numpy as np
from flint import fmpz_mat
from v20a3 import directions,degrees,results
from v20mfan import base,info,supp
from v20sector import Pull
def certificate(fresh=False):
    rays=Counter();witness=[];types=Counter();tried=0;zero=0
    total=0;families=0;reordered=0
    if fresh:from v20dd import fast_rays
    for g,((E,N,V),(L,S)) in enumerate(zip(directions('RV'),degrees('RV'),strict=True)):
        families+=1
        V=np.array(V,dtype=np.int64);P=base('RV',E,N)
        if fresh:
            try:expected=fast_rays(P,mode=3)
            except ArithmeticError:expected=fast_rays(P,mode=1)
            assert np.array_equal(V,expected)
        B,s,w=info('RV',V,E,N,P)
        assert list(s)==S and all(l>0 for l,t in zip(L,S)if t==0)
        total+=len(V);zero+=S.count(0)
        m={}
        for i in range(len(V)):
            if w[i]<=0:continue
            assert w[i] in (1,2) and s[i]%w[i]==0
            m[i]=int(s[i]//w[i]);assert m[i]in (1,2,3)
            rays[m[i],int(w[i])]+=1
            if w[i]==2:
                assert all(V[i,:-len(N)]%2==0)and all(V[i,-len(N):]%2==1)
                assert np.array_equal(B[i]%2,[0,0,0,0,1])
        if len(m)<2:continue
        faces=[]
        for p in P:
            U=np.array(supp(p),np.int64)
            assert max(abs(V.flat[k])for k in range(V.size)) * max(U.sum(1))<2**40
            val=V@U.T
            faces.append(val==val.min(1)[:,None])
        pairs=[]
        for i,j in combinations(m,2):
            if m[i]!=m[j]:continue
            tried+=1
            if not all(np.any(F[i]&F[j])for F in faces):continue
            assert m[i]==2
            # A direction is on the minimal joint normal cone iff every
            # monomial minimal for both i and j is minimal for it too.
            A=np.ones(len(V),bool)
            for F in faces:A&=np.all(F[:,F[i]&F[j]],axis=1)
            W=set(map(int,np.flatnonzero(A)))
            a,=[q for q in W if m.get(q)==1]
            c,=[q for q in W if m.get(q)==3]
            assert {q for q in W if m.get(q)==2}=={i,j}
            other=W-{i,j,a,c};o=None
            assert len(other)<=1
            if other:
                o,=other;assert w[o]==0 and s[o]==0
            def doubled(q):return (2//w[q])*V[q]
            rhs=doubled(a)+doubled(c)+(2*V[o] if other else 0)
            assert np.array_equal(doubled(i)+doubled(j),rhs)
            assert fmpz_mat(V[sorted(W)].tolist()).rank()==len(W)-1
            types[len(W)]+=1
            witness.append([g,i,j,a,c,o]);pairs.append((i,j))
        if not pairs:continue
        # Direct check on the only families where a same-slope pair exists.
        perm=sorted(range(len(V)),key=lambda q:m.get(q)==2)
        T=Pull(V[perm],P)
        bitmask=sum(1<<r for r,q in enumerate(perm)if m.get(q)==2)
        seen=set()
        def verify(K,d):
            if (K&bitmask).bit_count()<=1 or K in seen:return
            seen.add(K)
            assert K.bit_count()>d and not (K&-K)&bitmask
            for f in T.mesh(K,d):verify(f,d-1)
        for K in T.maximal:verify(K,T.n)
        T.mesh.cache_clear();T.size.cache_clear()
        reordered+=1
    assert families==1016 and total==29271
    assert types==Counter({4:40,5:33})
    return dict(scope='RV forward Mellin exponents, fixed generic b, all Taylor degrees.',
        all_fans_regenerated=bool(fresh),families=families,rays=total,
        positive=[[m,w,n]for (m,w),n in sorted(rays.items())],
        zero_slope_positive_integer_bound=zero,same_slope_pairs_checked=tried,
        joint_minimal_cone_sizes=types,families_retriangulated=reordered,
        ray_index_source='v20_MRV.jsonl.gz; zero-based',order='Pull all m!=2 and w<=0 before the positive m=2 rays',
        columns=['g','i','j','a','c','o'],identity='V_i/w_i+V_j/w_j=V_a/w_a+V_c/w_c+(V_o if o!=null else 0)',
        witnesses=witness)
if __name__=='__main__':
    d=certificate('--fresh'in sys.argv)
    print({k:v for k,v in d.items()if k!='witnesses'},flush=True)
    if '--fresh'in sys.argv:
        (results/'v20rmvsimple.json').write_text(json.dumps(d,separators=(',',':'))+'\n',encoding='utf8')
    else:
        old=json.loads((results/'v20rmvsimple.json').read_text(encoding='utf8'))
        assert old.pop('all_fans_regenerated') and not d.pop('all_fans_regenerated')
        assert old==json.loads(json.dumps(d))
