"""All-channel projected Laurent sums. Iterators return one exact block at a time.
Do not interpret unevaluated sectors or incomplete sums as physical zeros.
See derivations/v4toric.md for the order of limits. Zero-based detector indices.
"""
from v4toric import *
from v4series import coeffs,cauchy,summed,multiply
from v4loop import load,unpack,colors
from dataclasses import dataclass
import itertools
D=Poly([4,-2])
files={'RVq':'v4q_kernel.json.gz','RVg':'v4g_kernel.json.gz','RVs':'v4test_box_kernel.json.gz'}
sources=('RRg','RRi','RRq','RRs','RVq','RVg','RVs','UV')
@dataclass
class Term:
    src:str
    col:str
    w:Poly  # in eps
    num:tuple
    ext:tuple
    masks:tuple=()
    E:tuple=()
    m:int=0
    @property
    def n(self):
        return 5 if self.src.startswith('RR') else 4
    def prefactor(self,e):
        h=1-e
        u=const(self.n,e)*(mp.exp(mp.euler*e)*mp.gamma(h)/mp.gamma(2*h))**(self.n-2)/(2*h)
        if self.masks:
            u*=mp.exp(mp.euler*e)*mp.cospi(e)*mp.gamma(len(self.masks)-2-self.m+e)
        if self.src=='UV':u/=e
        return u*mp.fsum(rat(a)*e**i for i,a in enumerate(self.w.coeffs()))
    def systems(self,k,pair=None):
        for p in (combinations(range(self.n),2) if pair is None else [pair]):
            for order in sectors(self.n-2):
                if self.masks:
                    for j in range(len(self.masks)):
                        d,w=loop(order,k,self.ext,self.num,self.masks,self.E,self.m,j,p)
                        if w:yield d,w
                else:yield tree(self.n,order,k,self.ext,self.num,p)
    def cubes(self,k,pair=None):
        for d,w in self.systems(k,pair):
            for r in fan(d,w):yield transform(r,w)
def rrblocks(src):
    if src=='RRg':
        import cdrg5 as g
        for tag,v,ext,p,P in g.packed():
            for c,w in zip(colors,v):
                if w:yield c,D**p*F(6*w,g.NORM),ext,P
    elif src=='RRi':
        import cdri5 as i
        for (ext,p),(K,U) in i.data().items():
            for c,P in zip(colors,i.coeffs(K,U)):
                if P:yield c,D**p,ext,P
    elif src=='RRq':
        import cdrq5 as q
        for ext,p,t,P in q.blocks():yield colors[3+t],D**p*F(1,128),ext,P
    elif src=='RRs':
        import cdrs5 as s
        for i in (4,5,6):
            w=prod((D-j)/F(i-j) for j in (4,5,6) if i!=j)
            for ext,P in s.blocks(i).items():
                if P:yield 'S',w,ext,P
    elif src=='UV':
        import v4b_tree as b
        for tag,ext,p,P in b.rows():
            v=Poly([1])
            B=[v,Poly([]),Poly([])] if tag==0 else [Poly([]),v,Poly([])] if tag<=2 else [Poly([]),Poly([]),v] if tag==3 else [v,-v/2,Poly([])]
            for c,u in zip(colors,b.uv(B)):
                if u:yield c,u*D**p,ext,P
    else:raise KeyError(src)
def lower(num,E):
    a,*b=E
    if a:yield num,(a-1,*b),a*(a-1+D/2+sum(b))
    for k,(i,j) in enumerate(combinations(range(4),2)):
        if b[i]*b[j]:
            B=list(b);N=list(num)
            B[i]-=1;B[j]-=1;N[k]+=1
            yield tuple(N),(a,*B),b[i]*b[j]
def terms(src,col=None):
    if src not in sources:raise KeyError(src)
    if col is not None and col not in colors:raise KeyError(col)
    if src in files:
        obj=load(files[src])
        scale=F(*obj.get('multiplier',[1,1]))
        for c,ext,masks,ts in obj['rows']:
            if col is not None and col!=c:continue
            if masks[-1].bit_count()<2:continue
            rows=defaultdict(Poly)
            for t in ts:
                q,d,e,E=unpack(t)
                rows[e,E]+=scale*q*D**d
            m=0
            while rows:
                sub=defaultdict(Poly)
                for (e,E),w in rows.items():
                    if not w:continue
                    yield Term(src,c,(-1)**sum(E[1:])*w,e,tuple(ext),tuple(masks),E,m)
                    for x,y,t in lower(e,E):
                        sub[x,y]+=w*t/(m+1)
                m+=1;rows=sub
    else:
        for c,w,ext,P in rrblocks(src):
            if col is not None and c!=col:continue
            for e,q in P.terms():
                yield Term(src,c,w*q,tuple(map(int,e)),tuple(ext))
def moments(src,col,k,K,top=0,*,subset=None,pair=None,select_cubes=None):
    """Finite-block cut with all requested sums explicit. Not an error estimate.
    subset and select_cubes optional callables which restrict iterators, for tests.
    Use high precision. Gamma/exp conversion by Cauchy quadrature.
    """
    ts=terms(src,col)
    if subset:ts=subset(ts)
    v={a:defaultdict(lambda:mp.zero) for a in K}
    count=0
    for t in ts:
        it=t.cubes(k,pair)
        if select_cubes:it=select_cubes(it)
        cubes=summed(it,top+1,K)
        if all(not x for x in cubes.values()):continue
        count+=1
        p=cauchy(t.prefactor,-1,top+10)
        if t.src.startswith('RR'):p[-1]=mp.zero
        for a in K:
            for i,x in multiply(cubes[a],p,top).items():v[a][i]+=x
    if not count:raise ValueError('no blocks selected')
    return v
def beta_kernel(N,z):
    k=int(mp.floor(N*mp.mpf(z)))
    if not 0<k<N:raise ValueError('increase N for an interior beta kernel')
    from math import comb
    return {k+j:(N+1)*comb(N,k)*comb(N-k,j)*(-1)**j for j in range(N-k+1)}
def angular(M,N,z):
    """M(k) must provide a Laurent coefficient of the k-th univariate moment.
    The N -> infinity limit squeezes onto a strict interior point."""
    return mp.fsum(v*M(k) for k,v in beta_kernel(N,z).items())
def inventory():
    stats={}
    for src in sources:
        u=defaultdict(Counter)
        if src in files:
            obj=load(files[src])
            for c,ext,M,ts in obj['rows']:
                u[c].update(rows=1,terms=len(ts))
                u[c]['max_ext']=max(u[c]['max_ext'],len(ext))
                u[c]['max_N']=max(u[c]['max_N'],len(M))
                assert M[0]==0 and all(a&b==a for a,b in zip(M,M[1:]))
            del obj
        else:
            for c,w,ext,P in rrblocks(src):
                u[c].update(rows=1,terms=len(P))
                u[c]['max_ext']=max(u[c]['max_ext'],len(ext))
        print(src,dict(u),flush=True)
        stats[src]=u
    return stats
if __name__=='__main__':
    r=inventory()
    (ROOT/'results/v4inventory.json').write_text(json.dumps(r,indent=1)+'\n')
