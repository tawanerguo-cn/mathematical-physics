"""Sharper geometric pole bounds. Preserve joint ray valuations of each monomial."""
import json
from collections import Counter,defaultdict
from math import prod
import numpy as np
from v20rfthirteen_fan import geometry,grouped
from v20rfthirteen_powers import units,support,results,emit,bounds

def bound_joint(key,data,cut=-5):
    I,p,J=key;M=tuple(sorted(set(J)))
    R,L,C=support(p,M)
    critical=defaultdict(lambda:defaultdict(dict))
    for m,A in grouped(key,data).items():
        limits=L@np.array(m)
        entries=[]
        for e,w in A.items():
            j=next(i for i,q in enumerate(w.coeffs())if q)
            if j-1-R.shape[1]<=cut:entries.append((j,e))
        for h in range(0,len(entries),512):
            B=entries[h:h+512]
            e=np.array([t for j,t in B])
            W=(e@R.T+limits<=0).astype(np.int8)
            z=(W@C).max(1)
            for (j,t),n in zip(B,z):
                if j-1-n>cut:continue
                if j-1-n<cut:return int(j-1-n)
                critical[j][m][t]=A[t][j]
    P=geometry(p,M)[-1]
    ctx=P[0].context()
    for j,terms in critical.items():
        if len(terms)==1:return cut
        # Only these lowest Taylor coefficients can still reach the cut.
        low=tuple(map(min,zip(*terms)))
        shift=tuple(map(min,zip(*(e for A in terms.values()for e in A))))
        cost=sum(len(A)*prod(len(f)**(a-b)for f,a,b in zip(P,m,low))for m,A in terms.items())
        if cost>1500000:return cut
        total=ctx.constant(0)
        for m,A in terms.items():
            B=ctx.from_dict({tuple(a-b for a,b in zip(e,shift))+(0,):z for e,z in A.items()})
            for f,a,b in zip(P,m,low):
                if a>b:B*=f**(a-b)
            total+=B
        limits=L@np.array(low)+R@np.array(shift)
        ex=[]
        for e,w in total.terms():
            ex.append(tuple(map(int,e[:-1])))
            if len(ex)==512:
                W=(np.array(ex)@R.T+limits<=0).astype(np.int8)
                if j-1-(W@C).max()<=cut:return cut
                ex.clear()
        if ex:
            W=(np.array(ex)@R.T+limits<=0).astype(np.int8)
            if j-1-(W@C).max()<=cut:return cut
    return cut+1
def main():
    path=results/'v20rfthirteen_powers.json'
    old=json.loads(path.read_text('utf8'))
    assert 'lower'in old
    table=old.get('raywise',old['lower'])
    out={};counts=Counter()
    for k,(key,T)in units():
        out[k]={}
        subset={c:V for c,V in T.items() if table[k][str(c)]<=-5}
        if subset:
            near=bounds(key,subset,-5)
            print('lowest powers',k,sum(map(len,near.values())),flush=True)
        for c,V in T.items():
            j=table[k][str(c)]
            val=bound_joint(key,near[c])if j<=-5 else j
            assert val>=j,(k,c,j,val)
            out[k][str(c)]=val
            counts[j,val]+=1
    assert out.keys()==table.keys()
    for fname in ('rows','children'):
        p=results/f'v20rfthirteen_{fname}.json'
        if not p.exists():continue
        for k,v in json.loads(p.read_text('utf8')).items():
            for c,z in v['b'].items():
                if z:assert min(map(int,z))>=out[k][c],(k,c,z,out[k][c])
    print('refinements',counts,flush=True)
    old.update(lower=out,raywise=table)
    emit(path,old)
if __name__=='__main__':main()
