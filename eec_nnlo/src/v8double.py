"""Exact unpolarized double-collinear residue of all five-body tree sources."""
from v8ideal import *
from itertools import permutations
from v4moments import D
import gzip
def rows():
    raw=defaultdict(lambda:C.constant(0))
    joint=defaultdict(lambda:C.constant(0))
    for src in ('RRs','RRq','RRg','RRi'):
        for c,w,F,p in rrblocks(src):
            if not any((u&v)==0 for u in F for v in F if u.bit_count()==v.bit_count()==2):continue
            for j,b in enumerate(w.coeffs()):
                if b:raw[c,j,tuple(sorted(F))]+=p*b/12
    for perm in permutations(range(5)):
        masks=[sum(1<<perm[i] for i in range(5) if m>>i&1) for m in range(32)]
        maps=[C.gen(edges.index(tuple(sorted((perm[i],perm[j]))))) for i,j in edges]
        a=masks.index(3);b=masks.index(12)
        for (c,j,F),p in raw.items():
            if p and a in F and b in F: joint[c,j,tuple(sorted(masks[m] for m in F))]+=p.compose(*maps)
    return {k:p for k,p in joint.items() if p}
def saved():
    file=root/'build/v8double.gz'
    if not file.exists():
        data=rows()
        with gzip.open(file,'wt',compresslevel=1) as f:
            for (c,j,F),p in data.items():
                f.write(json.dumps([c,j,F,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
        return data
    with gzip.open(file,'rt') as f:return {(c,j,tuple(E)):C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms}) for c,j,E,terms in map(json.loads,f)}
from functools import lru_cache
T=fmpq_mpoly_ctx.get(('x','y','H','A','B','e','a','b','d','g','w'))
x,y,H,A,B,e,a,b,d,g,w=T.gens()
m=2-2*e;O=T.constant(0)
xx=x*(1-x);yy=y*(1-y)
table={(0,1):a*A,(2,3):b*B,(0,4):x*A,(1,4):(1-x)*A,(2,4):y*B,(3,4):(1-y)*B}
for i,(l,h) in enumerate(((x,1),(1-x,-1))):
    for j,(r,k) in enumerate(((y,1),(1-y,-1))):
        table[i,j+2]=l*r*H+h*r*d+k*l*g+h*k*w+(1-l)*r*a*B+l*(1-r)*b*A
full=[table[o] for o in edges]
face=[f.subs({j:0 for j in range(6,11)}) for f in full]
@lru_cache(None)
def mass(z):return sum(f for (i,j),f in zip(edges,face) if z>>i&1 and z>>j&1)
@lru_cache(None)
def monomial(term,r,s):
    z=prod(f**int(j) for f,j in zip(full,term) if j)
    t=defaultdict(dict)
    for u,c in z.terms():
        i,j,l,n,v=map(int,u[6:])
        if 2*i+l+v==2*r and 2*j+n+v==2*s:t[l,n,v][u[:6]+(0,)*5]=c
    av={(0,0,0):m*m,(2,0,0):4*xx*H*B*m,(0,2,0):4*yy*H*A*m,(0,0,2):4*xx*yy*A*B*m,
        (1,1,1):8*xx*yy*H*A*B,(2,2,0):16*xx*yy*H**2*A*B}
    return sum((T.from_dict(f)*av[k] for k,f in t.items()),O)*A**(1-r)*B**(1-s)
@lru_cache(None)
def change(n,i):
    z=sum(p for (j,k),p in zip(edges,full) if n>>j&1 and n>>k&1)
    assert not z.derivative(10)
    assert not z.derivative(8+i)
    return z.derivative(6+i)
def test(rows):
    tab=defaultdict(lambda:defaultdict(lambda:O))
    for (c,k,F),p in rows.items():
        r,s=F.count(3)-1,F.count(12)-1
        E=tuple(i for i in F if i not in (3,12))
        if r==s==0:u=p.compose(*face)*A*B*m*m
        else:u=sum((monomial(u,r,s)*q for u,q in p.terms()),O)
        if u:tab[c][E]+=u*e**k
        def jet(l,h):
            return sum((monomial(z,l,h)*q for z,q in p.terms()),O)*e**k
        if r:
            v=jet(0,s)/A
            for j in E:tab[c][tuple(sorted(E+(j,)))]-=v*change(j,0)
        if s:
            v=jet(r,0)/B
            for j in E:tab[c][tuple(sorted(E+(j,)))]-=v*change(j,1)
        if r and s:
            v=jet(0,0)/(A*B)
            for l,j in enumerate(E):
                for h,i in enumerate(E):
                    tab[c][tuple(sorted(E+(i,j)))]+=(1+(l==h))*v*change(j,0)*change(i,1)
    log('composed',[(c,len(z)) for c,z in tab.items()])
    out={}
    for c,z in tab.items():
        for n in sorted({i for E in z for i in E},key=lambda n:len(mass(n)),reverse=True):
            t=defaultdict(lambda:defaultdict(lambda:O))
            for E,N in z.items():
                if N:t[tuple(z for z in E if z!=n)][E.count(n)]+=N
            z={}
            for E,r in t.items():
                j=max(r);v=sum((q*mass(n)**(j-k) for k,q in r.items()),O)
                if not v:continue
                while j and not v%mass(n):j-=1;v=v/mass(n)
                z[tuple(sorted(E+(n,)*j))]=v
        log('reduced',c,len(z),max((len(w) for w in z.values()),default=0))
        if not z:out[c]=(O,T.constant(1));continue
        M=Counter()
        for E in z:M|=Counter(E)
        log(c,M)
        num=sum((w*prod(mass(j) for j in (M-Counter(E)).elements()) for E,w in z.items()),O)
        den=m*m*A*B*prod(mass(j) for j in M.elements())
        h=num.gcd(den)
        out[c]=num/h,den/h
        log(c,len(num),len(out[c][0]),len(out[c][1]),str(out[c][1])[:110])
    return out

def proof(out):
    def N(H,A,B): return (1-e)*(2*H*(H+A+B)+(1-e)*(A*A+B*B)-2*e*A*B)
    def q(x):return 2-(3+e)*x
    def gg(x):return 2*(1-x)**2
    def ff(x):return 2*x*(1-e-2*x)
    target=dict(FFF=(N(H,A,B)*q(xx)*q(yy),6*A*B*xx*yy),
        FFA=(B*N(B,H,A)*gg(xx)*q(yy)+A*N(A,H,B)*gg(yy)*q(xx),6*H*A*B*xx*yy),
        FFf=(B*N(B,H,A)*ff(xx)*q(yy)+A*N(A,H,B)*ff(yy)*q(xx),6*(1-e)*H*A*B*xx*yy))
    obj={}
    for c,(p,dn) in out.items():
        n,qc=target.get(c,(O,1))
        log(c,p*qc==n*dn)
        assert p*qc==n*dn,c
        obj[c]=dict(numerator=str(p),denominator=str(dn))
    return obj
if __name__=='__main__':
    rows=saved();log('loaded',len(rows))
    out=test(rows)
    data=proof(out)
    (root/'results/v8double.json').write_text(json.dumps(data,indent=1)+'\n')
