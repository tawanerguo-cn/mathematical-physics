"""Compute and certify normalized chamber volumes and singular face ranks."""
from v18fan import *
from v18powers import measure,powers
from functools import lru_cache
def live(r):
    e,d=profile(r)
    hard=[i for i in range(5)if not e[i]]
    return any(all(d[edges.index(p)]==0 for p in combinations(I,2))for I in combinations(hard,3))
def matrix(L):
    X,V,F=charts_geom(L)
    E=[((0,0)+tuple(map(int,v[:3])),tuple(map(int,X@v)))for v in V]
    return V,F,E
def geometry():
    R=directions();H=Counter();sets=Counter();atlas=[];weights=Counter()
    for L in charts():
        V,F,E=matrix(L)
        labels=[R.index(orbit(*u))for u in E]
        log=np.array([live(r)for r in E])
        for row in F:
            a=row[log[row]]
            H[len(a)]+=1
            assert len(a)<=4
            if len(a)==4:
                x=orbit(*(tuple(map(int,np.array([E[j][i] for j in a]).sum(0)))for i in range(2)))
                sets[x]+=1
                weights[x]=sum(measure(E[j])for j in a)
        atlas.append([L,V.tolist(),F.tolist(),labels])
    print(H,len(sets),sum(v for k,v in sets.items()if live(k)),flush=True)
    return dict(atlas=atlas,hist=dict(H),rates=[dict(e=e,d=d,weight=measure(r),log=live(r))for r in R for e,d in [profile(r)]],leading=[dict(r=k,number=v,power=weights[k],resolved=live(k))for k,v in sorted(sets.items())])
if __name__=='__main__':
    out=geometry();out['before']=powers()
    (root/'results/v18cert.json').write_text(json.dumps(out)+'\n')
