"""Bound the possible h poles for all three unresolved cuts, before cancellations.
Only denominator patterns enter. A finite union over all external permutations
gives a conservative envelope also when a loop path must be reversed.
"""
from v4certificate import *
from v4moments import rrblocks
from functools import lru_cache
@lru_cache(None)
def perms(n):
    masks=list(range(2**n))+[-(1<<i) for i in range(n)]
    return [{m:(sum((1<<p[i]) for i in range(n) if m>>i&1) if m>=0 else -(1<<p[(-m).bit_length()-1])) for m in masks} for p in permutations(range(n))]
def patterns():
    tab=defaultdict(set);res={}
    for s in ['RRg','RRi','RRq','RRs','UV']:
        tag='UV' if s=='UV' else 'RR'
        for c,p,ext,P in rrblocks(s):tab[tag].add(tuple(sorted(ext)))
    for file in files.values():
        obj=load(file)
        for c,ext,M,P in obj['rows']:tab[masks_to_type(M)].add(tuple(ext))
        del obj
    for tag,rows in tab.items():
        n=5 if tag=='RR' else 4
        res[tag]={tuple(sorted(p[x] for x in row)) for p in perms(n) for row in rows}
    return res
@lru_cache(None)
def bound(n,tag,hats):
    def val(mask):
        if mask<0:return min(a for e,a in zip(combinations(range(n),2),hats) if -mask in [1<<j for j in e])
        return min(a for e,a in zip(combinations(range(n),2),hats) if all(mask>>j&1 for j in e))
    m={k:val(k) for k in set(x for row in patt[tag] for x in row)}
    return max(sum(m[i] for i in row) for row in patt[tag])
def intercept(name,R,ds):
    n,h,t,j=parse(name);r=n-2
    V=np.cumsum(R[:,r:r+max(h)],axis=1)
    base=sum((V[:,i]*v for i,v in enumerate(ds)))-sum(V[:,l-1]*(i+1) for i,l in enumerate(h[-r:]))
    S={}
    for e,l in zip(combinations(range(n),2),h):
        S[e]=sum((R[:,i-2] for i in e if i>=2),start=np.zeros(len(R),dtype=np.int64))+(V[:,l-1] if l else 0)
    u=np.min(list(S.values()),axis=0)
    tag=t if t else group(name)
    costs=np.array([bound(n,tag,tuple(map(int,v))) for v in (np.array(list(S.values()))-u).T])
    base-=2*costs
    if t:
        M=canon_masks(t)
        a=[R[:,k] for k in range(R.shape[1]-len(t),R.shape[1])]
        a.insert(j,np.zeros(len(R),dtype=np.int64))
        f=np.min([a[i]+a[k]+s for i,k in combinations(range(len(M)),2) for e,s in S.items()
                 if all((M[i]^M[k])>>p&1 for p in e)],axis=0)
        base+=2*sum(a)-2*len(t)*(f-u)
    return base
def main():
    global patt
    patt=patterns()
    print('patterns',[(k,len(v)) for k,v in patt.items()],flush=True)
    ds=defaultdict(set)
    for n in [4,5]:
        for o,s,h in angles(n):ds[n,h].add(tuple(1+len(t) for i,t in s))
    poles=defaultdict(Counter);ab=defaultdict(Counter)
    for i in range(6):
        f=open(ROOT/f'build/v4cells{i}')
        for row in open(ROOT/f'build/v4fan{i}'):
            name,w,d,num,*_=row.split()
            n,h,t,j=parse(name)
            d=int(d);num=int(num);g=group(name)
            R=np.array([next(f).split()[2:] for j in range(num)],dtype=np.int64)
            V,I=np.unique(R.reshape(-1,d),axis=0,return_inverse=True)
            I=I.reshape(num,d)
            B=slope(name,V)
            A=np.min([intercept(name,V,q) for q in ds[n,h]],axis=0)
            assert np.all((B>0)|(A>0))
            ab[g].update([(int(a),int(b)) for a,b in zip(A,B)])
            possible={Fraction(k,int(b)) for a,b in zip(A,B) if b for k in range(1,1-int(a))}
            for p in possible:
                z=B*p.numerator
                active=(z%p.denominator==0)&(A+z//p.denominator<=0)
                powers=int(active[I].sum(axis=1).max())
                poles[g][p]=max(poles[g][p],powers)
        print(i,[(g,len(v),max(v),sum(v.values())) for g,v in poles.items()],flush=True)
    out={}
    for g,tab in poles.items():
        rows={str(x):tab[x] for x in sorted(tab)}
        print(g,rows,flush=True)
        out[g]=dict(bound=rows,intercept_slope=[[a,b,k] for (a,b),k in sorted(ab[g].items())])
    (ROOT/'results/v4poles.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main()
