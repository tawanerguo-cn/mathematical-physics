"""Collinear ideal membership, all original tree sources with symbolic CDR dimension."""
from v8trace import rrblocks,edges,Q,C,lcm,Counter,defaultdict,combinations,root,json,log
from flint import fmpq_mpoly_ctx
from math import prod
V=fmpq_mpoly_ctx.get(('x','a','b','c','d','e','f'))
x,*g=V.gens()
zero=V.constant(0)
def edge(i,j):return edges.index(tuple(sorted((i,j))))
def one(raw,i,j):
    mask=(1<<i)|(1<<j)
    rest=[k for k in range(5) if k not in (i,j)]
    args=[None]*10
    args[edge(i,j)]=zero
    for k,u in zip(rest,g):
        args[edge(i,k)]=x*u;args[edge(j,k)]=(1-x)*u
    for (k,l),u in zip(combinations(rest,2),g[3:]):args[edge(k,l)]=u
    def mass(m):return sum(y for (a,b),y in zip(edges,args) if m>>a&1 and m>>b&1)
    rows=defaultdict(list)
    count=0
    for (c,k,E),p in raw.items():
        if not p:continue
        assert sum((m>>i)&1 and m.bit_count()==2 for m in E)<=2
        if E.count(mask)!=2:continue
        count+=1
        assert all((m&mask) in (0,mask) for m in E)
        F=tuple(m for m in E if m!=mask)
        vs=[p.compose(*args)]+[(p.derivative(edge(i,a))-p.derivative(edge(j,a))).compose(*args) for a in rest]
        if any(vs):rows[c,k].append((F,vs))
    terms=0
    for (c,k),a in rows.items():
        M=Counter()
        for F,_ in a:M|=Counter(F)
        nums=[zero]*4
        for F,vs in a:
            den=prod(mass(m) for m in (M-Counter(F)).elements())
            for ix,b in enumerate(vs):
                if b:
                    z=b*den;terms+=len(z)
                    nums[ix]+=z
        assert not any(nums),(i,j,c,k,[(ix,len(w)) for ix,w in enumerate(nums)])
    return count,len(rows),terms
def check():
    data={}
    for src in ('RRg','RRi','RRq','RRs'):
        raw=defaultdict(lambda:C.constant(0))
        for c,w,E,p in rrblocks(src):
            for k,b in enumerate(w.coeffs()):
                if b:raw[c,k,tuple(sorted(E))]+=b*p
        log(src,len(raw))
        data[src]={}
        for i,j in edges:
            r=one(raw,i,j)
            log(i,j,r)
            data[src][str((i,j))]=r
    return data
if __name__=='__main__':
    (root/'results/v8ideal.json').write_text(json.dumps(check(),indent=1)+'\n')
