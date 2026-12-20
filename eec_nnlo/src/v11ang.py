"""Five-body angular kernel at fixed shape. All labelled rows, all raw propagators."""
from v8full import cached,edges,Q,root,log,json,Counter,defaultdict,fmpq_mpoly_ctx
from math import prod
import gzip
C=fmpq_mpoly_ctx.get(('u','v','g','j'))
u,v,g,j=C.gens()
cols=('FFF','FFA','FAA','FFf','FAf','S')
a=b=Q(8,25);c=Q(2,25);S=Q(7,25);T=c*S/a/b
I=C.constant(1)
# u,v are projections onto n, transverse in-plane to n; g,j for second measured leg.
R=[(1-u)/3,(2+u-v)/6,(2+u+v)/6]
U=[(1-g)/3,(2+g-j)/6,(2+g+j)/6]
s=[c*I,*[a*x for x in R],*[b*x for x in U],*[S*I/3]*3]
masses={m:sum(x for x,(i,k) in zip(s,edges) if m>>i&1 and m>>k&1) for m in range(3,31) if m.bit_count()>=2}
dep=[m for m,p in masses.items() if p.total_degree()]
assert len(dep)==18 and sum(s)==I
def build():
    out=root/'build/v11ang'
    out.mkdir(exist_ok=True,parents=True)
    tab=cached()
    for col in cols:
        if (out/f'{col}.gz').exists():continue
        data=defaultdict(lambda:0*I)
        for k,F,p in tab:
            if k!=col:continue
            key=tuple(m for m in F if m in dep)
            data[key]+=p.compose(*s)/prod(masses[m][(0,0,0,0)]for m in F if m not in dep)
        log(col,'affine',len(data))
        count=Counter()
        for f in data:count|=Counter(f)
        for m in sorted(dep,key=lambda m:(len(masses[m]),m)):
            merged=defaultdict(lambda:0*I)
            mult=[masses[m]**i for i in range(count[m]+1)]
            for key,p in data.items():
                if p:merged[tuple(k for k in key if k!=m)]+=p*mult[count[m]-key.count(m)]
            data=merged
        N=data[()]
        for m in dep:
            while count[m] and not N%masses[m]:
                count[m]-=1
                N=N/masses[m]
        log(col,'N',len(N),N.degrees(),N.total_degree(),list(count.values()))
        with gzip.open(out/f'{col}.gz','wt') as f:
            json.dump([list(map(int,count.elements())),[[list(map(int,t)),str(q)]for t,q in N.terms()]],f)
if __name__=='__main__':build()
