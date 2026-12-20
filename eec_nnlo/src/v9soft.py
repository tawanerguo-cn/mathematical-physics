"""Simultaneous double-soft current directly from bare traces in CDR."""
from v8ideal import *
from itertools import permutations
import gzip
from functools import lru_cache
from math import prod
def degree(m):
    k=(m&28).bit_count()
    return 2 if k==0 else 1 if k==1 else 0
def lead():
    total=defaultdict(lambda:C.constant(0))
    for src in ('RRs','RRq','RRg','RRi'):
        raw=defaultdict(lambda:C.constant(0))
        for c,w,F,p in rrblocks(src):
            for j,b in enumerate(w.coeffs()):
                if b:raw[c,j,tuple(sorted(F))]+=p*b/12
        log(src,len(raw))
        for i,j in edges:
            perm=[i,j]+[k for k in range(5) if k not in (i,j)]
            idx=[perm.index(k) for k in range(5)]
            masks=[sum(1<<idx[l] for l in range(5) if m>>l&1) for m in range(32)]
            maps=[C.gen(edge(idx[k],idx[l])) for k,l in edges]
            for (c,n,E),p in raw.items():
                F=tuple(sorted(masks[m] for m in E))
                d=sum(map(degree,F))
                if d<4 or not p:continue
                q=p.compose(*maps)
                if d==4:u=q.subs({k:0 for k in range(7)})
                else:u=C.from_dict({e:w for e,w in q.terms() if sum(e[:7])+e[0]<=d-4})
                if u:total[c,n,F]+=u
    log('reps',len(total))
    tab=defaultdict(lambda:C.constant(0))
    for i,j in [(0,1),(1,0)]:
        for p in permutations([2,3,4]):
            idx=(i,j)+p
            masks=[sum(1<<idx[l] for l in range(5) if m>>l&1) for m in range(32)]
            maps=[C.gen(edge(idx[k],idx[l])) for k,l in edges]
            for (c,n,E),u in total.items():
                F=tuple(sorted(masks[m] for m in E))
                tab[c,n,F]+=u.compose(*maps)
    log('all',len(tab))
    return {k:p for k,p in tab.items() if p}
def cache():
    file=root/'build/v9soft.gz'
    if not file.exists():
        data=lead()
        with gzip.open(file,'wt',compresslevel=1) as f:
            for (c,j,F),p in data.items():
                f.write(json.dumps([c,j,F,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
        return data
    with gzip.open(file,'rt') as f:return {(c,j,tuple(E)):C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms}) for c,j,E,terms in map(json.loads,f)}
if __name__=='__main__':
    data=cache()
    b=Counter((c,sum(map(degree,E))-sum(e[:7])-e[0]) for (c,k,E),p in data.items() for e,w in p.terms())
    log(len(data),b)
W,*_=C.gens()
from flint import fmpq_poly as Poly
ep=Poly([0,1])
one=C.constant(1)
hard=(4,8,16)
pairs=list(combinations(hard,2))
@lru_cache(None)
def mass(m):
    return sum(z for (i,j),z in zip(edges,C.gens()) if m>>i&1 and m>>j&1 and ((i<2)+(j<2))==degree(m))
def make():
    tab=defaultdict(lambda:defaultdict(lambda:C.constant(0)))
    def send(c,F,p,u):
        E=tuple(sorted(F))
        for j,a in enumerate(u.coeffs()):
            if a:tab[c,j][E]+=a*p
    for (c,k,F),p in cache().items():
        assert all(sum(v[:7])+v[0]==sum(map(degree,F))-4 for v,w in p.terms())
        tab[c,k][tuple(sorted(m if degree(m)>0 else m&28 for m in F))]+=p
    # Subtract the prediction, grouping by labelled hard gluon.
    for g in hard:
        i,j=[x for x in hard if x!=g]
        H,A,B=map(mass,(i+j,i+g,j+g))
        C0=(i+g,j+g)
        def coeff(a,b):return [('F',2),('A',-1)] if g not in (a,b) else [('A',1)]
        def add(c,P,F,u=Poly([1])):
            for p,q in [(2*H*(H+A+B),1-ep),(A*A+B*B,(1-ep)**2),(-2*A*B,ep*(1-ep))]:
                send('F'+c,C0+tuple(F),p*P,-q*u/3)
        for a,b in pairs:
            x,y=a+1,b+1
            r,s=a+2,b+2
            U,V=a+3,b+3
            L=mass(a+b)
            cross=mass(x)*mass(s)+mass(y)*mass(r)
            diff2=(mass(x)*mass(s)-mass(y)*mass(r))**2
            for k,w in coeff(a,b):
                for h,l in pairs:
                    for z,n in coeff(h,l):
                        label=''.join(sorted(k+z,reverse=True))
                        add(label,L*mass(h+l)*w*n,(x,y,h+2,l+2),Poly([Q(1,2)]))
                # connected gg and secondary fermion emissions
                for p,F0 in [(L,(x,s,3)),(L,(y,r,3)),(-L**2,(x,y,r,s))]:
                    add(k+'A',w*p,F0,Poly([Q(1,2)]))
                    add(k+'A',-w*p*cross,F0+(U,V),Poly([Q(1,4)]))
                add(k+'A',w*diff2,(3,3,U,U,V,V),(1-ep)/2)
                add(k+'A',-w*L,(3,U,V))
                add(k+'f',w*L,(3,U,V))
                add(k+'f',-w*diff2,(3,3,U,U,V,V))
    return tab
def combine(data):
    M=Counter()
    for E,p in data.items():
        if p:M|=Counter(E)
    for m,j in sorted(M.items(),key=lambda z:len(mass(z[0]))):
        dest=defaultdict(lambda:C.constant(0))
        for E,p in data.items():
            if p:dest[tuple(k for k in E if k!=m)]+=p*mass(m)**(j-E.count(m))
        data=dest
    return data.get((),C.constant(0)),M
def verify():
    tab=make()
    out={}
    for (c,k),r in sorted(tab.items()):
        p,m=combine(r)
        log(c,k,len(r),len(p))
        if p:log(str(p)[:110])
        out[c+'_'+str(k)]=dict(rows=len(r),terms=len(p),degree=sum(m.values()))
    assert not any(d['terms'] for d in out.values())
    return out
if __name__=='__main__':
    (root/'results/v9soft.json').write_text(json.dumps(verify(),indent=1)+'\n')
