"""Ray classification of the 1016 RV Mellin families; the internal loop simplex is projective."""
from v20a3 import directions,degrees,results
from v20mfan import base,supp
from itertools import combinations
from collections import Counter,defaultdict
from functools import lru_cache
import json,numpy as np

def swap(m):return (m&3)|((m&4)<<1)|((m&8)>>1)
def lanes():
    for g,((e,M,V),(L,S))in enumerate(zip(directions('RV'),degrees('RV'),strict=True)):
        for i,(v,l,s)in enumerate(zip(V,L,S,strict=True)):
            w=v[1]
            if w<=0: continue
            k=abs(v[0])//w
            assert k in (0,1)and abs(v[0])==k*w
            sw=v[0]<0
            ex=lambda m:swap(m) if sw else m
            A=tuple(sorted(map(ex,e)));N=tuple(map(ex,M))
            he=3+4*k
            a=min(v[0],0)
            assert all(j+a==-w*int(not ex(m)&~he)for m,j in zip(sorted(set(e)),v[2:-len(M)],strict=True))
            r=tuple(2*t+a for t in v[-len(M):])
            ell=bool(any(r))
            if ell:
                assert set(r)<={-w,w}and min(r)==-w
                I=tuple(j for j,t in enumerate(r)if t==-w)
                assert I==tuple(j for j,m in enumerate(N)if not (m^N[I[0]])&~he)
                assert (N[I[0]]^N[I[-1]]).bit_count()>=2
            else:I=()
            m=1+k+int(ell)
            assert s==m*w and l%w==0
            yield g,i,k,int(ell),A,N,I,sw,w,l//w
def simultaneous():
    reps=defaultdict(list)
    for g,i,k,j,A,N,I,sw,w,l in lanes():reps[g,1+k+j].append(i)
    out=[]
    for (g,m),vs in reps.items():
        if len(vs)<2:continue
        E,N,V=directions('RV')[g]
        T=[np.array(supp(p),int)for p in base('RV',E,N)]
        for i,j in combinations(vs,2):
            B=np.array([V[i],V[j]])
            if all(np.min((B@u.T).sum(0))==np.min(B@u.T,axis=1).sum()for u in T):
                out.append([g,m,i,j])
    return out
def direct():
    """Independent list from physical loop chains and non-scaleless plane averages."""
    for g,(e,M,V)in enumerate(directions('RV')):
        for sw,k in [(0,0),(0,1),(1,1)]:
            E=tuple(sorted(swap(m) if sw else m for m in e))
            N=tuple(swap(m) if sw else m for m in M)
            mask=7 if k else 3
            for j in (0,1):
                if j:
                    choices={tuple(t for t,h in enumerate(N)if not (h^l)&~mask) for l in N}
                    choices=[q for q in choices if (N[q[0]]^N[q[-1]]).bit_count()>=2]
                else:
                    choices=[()]if any(((p^q)&~mask)and(p^q).bit_count()>=2 for p,q in combinations(N,2))else []
                for I in choices:
                    if k:
                        W=set(E)
                        if j:W|={N[i]^N[l] for i,l in combinations(I,2)}
                        if 7 not in W and not {5,6}<=W:continue
                    yield g,k,j,sw,I
def inventory():
    allrays=list(lanes())
    tags=defaultdict(Counter);examples=defaultdict(list);multi=simultaneous()
    assert len({t[0]for t in allrays})==1016
    d=Counter(direct())
    assert d==Counter((g,k,j,int(s),I)for g,i,k,j,E,N,I,s,w,l in allrays)
    for g,i,k,j,E,N,I,s,w,l in allrays:
        name=str(k)+str(j);tags[name][len(I)]+=1
        examples[name].append([g,i,E,N,I,int(s),w,l])
    assert all(m==2 for g,m,i,j in multi)
    return dict(scope='Small x Mellin RV only; joint exponents m=1+k+ell.',families=1016,rays=len(allrays),physical_matches=len(d),
                tags={k:dict(v)for k,v in tags.items()},pairwise=multi,rows=examples,
                keys=['family','ray','E','N','I','swap23','w','minimum_integer'])
if __name__=='__main__':
    data=inventory()
    print(data['tags'],'resonances',len(data['pairwise']))
    (results/'v20rmv.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
