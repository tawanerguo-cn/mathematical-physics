"""Uninterpolated trace at the 0123 mass pole, after the full labelled sum."""
from v7curve import sample,system,rrblocks,Fibre,root
from flint import fmpq as Q, fmpq_poly as P, fmpq_mpoly_ctx
from itertools import permutations,combinations
from collections import Counter,defaultdict
from math import lcm
from functools import lru_cache
import time,json,sys,gzip
start=time.monotonic()
def log(*x):print('%.2f'%(time.monotonic()-start),*x,flush=True)
edges=list(combinations(range(5),2))
C=fmpq_mpoly_ctx.get(tuple('s%d%d'%(i+1,j+1) for i,j in edges))
def labelled():
    # maps original -> canonical
    tab=defaultdict(lambda:C.constant(0))
    for src in ('RRs','RRq','RRi','RRg'):
        raw=defaultdict(lambda:C.constant(0))
        for c,u,ext,p in rrblocks(src):
            if u(0) and any(m.bit_count()==4 for m in ext):
                assert p.context()==C
                raw[c,tuple(sorted(ext))]+=p*u(0)/12
        log(src,len(raw))
        for perm in permutations(range(5)):
            masks=[sum(1<<perm[i] for i in range(5) if m>>i&1) for m in range(32)]
            idx={a:edges.index(tuple(sorted((perm[i],perm[j])))) for a,(i,j) in enumerate(edges)}
            # python-flint returns self on same-context projection, so explicitly compose.
            for (c,ext),p in raw.items():
                if not p:continue
                E=tuple(sorted(masks[m] for m in ext))
                if 15 in E:tab[c,E]+=p.compose(*(C.gen(idx[k]) for k in range(10)))
        log('labelled',len(tab),sum(map(len,tab.values())))
    return [(c,E,p) for (c,E),p in sorted(tab.items()) if p]
def cache(rebuild=False):
    file=root/'build/v8label.gz'
    if rebuild or not file.exists():
        tab=labelled()
        with gzip.open(file,'wt',compresslevel=1) as f:
            for c,E,p in tab:
                f.write(json.dumps([c,E,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
        return tab
    with gzip.open(file,'rt') as f:
        return [(c,tuple(E),C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms})) for c,E,terms in map(json.loads,f)]
R=fmpq_mpoly_ctx.get(('v','X','t'))
v,X,t=R.gens()
I=R.constant(1)
def embed(p):return R.from_dict({(0,0,i):c for i,c in enumerate(p.coeffs()) if c})
def extract(p):
    assert not p or max(p.degrees()[:2])==0
    return P([p[0,0,i] for i in range(p.degrees()[2]+1)])
def array(p):return list(map(str,p.coeffs()))
def canonical(n,d):
    g=n.gcd(d)
    n,d=n//g,d//g
    return n/d[d.degree()],d/d[d.degree()]
class Project:
    def __init__(self,shape):
        z,S,r,q,h=shape
        t0,D1,D2,D3=system(shape)
        self.t0=t0;self.curve=D1*D2*D3
        T=z*S/(1-z+z*S);L=1-S;h0=1-z*L
        H=self.H=h0+z*L*v
        d=[x*y/T for x,y in zip(r,q)]
        self.mid=t*(r[0]*q[2]+r[2]*q[0])/T-(t+d[0]-d[1])*(1/T-1-t-d[2])/2
        self.g=(X-self.mid)**2-embed(D1*D2)/4
        h12=(r[0]+r[1])*(q[0]+q[1])/T-t
        s={(0,1):z*L**2*v*(1-v)*t}
        for i in range(3):
            s[0,i+2]=L*v*H*r[i]*t
            s[1,i+2]=L*h0*(1-v)*q[i]*t
        s[2,3]=S*H*t*h12;s[2,4]=S*H*X;s[3,4]=S*H*(t*(1-h12)-X)
        assert sum(s.values())==H*t
        mm=self.mm={m:sum(a for (i,j),a in s.items() if m>>i&1 and m>>j&1) for m in range(32) if m.bit_count()>=2}
        f=self.f=(-r[2]*H**2+(1+h0*r[2]*q[2]-h0*T*t)*H-h0*q[2])/z
        assert t*f==mm[15]
        self.a=f[2,0,0];self.b=f.derivative(0).subs({0:0})
        self.fsq=(f/self.a)**2
        self.scale=lcm(*(int(c.q) for a in s.values() for c in a.coeffs()))
        self.polys=[s[e]*self.scale for e in edges]
    def rem(self,p):return (p%self.fsq)%self.g
    def red(self,p):return (p%self.f)%self.g
    def conj(self,p,i):
        y=(v,X)[i]
        return p+p.derivative(i)*((-self.b/self.a if not i else 2*self.mid)-2*y)
    def trace(self,n,d):
        for i in (1,0):
            dc=self.conj(d,i)
            a=self.red(n*dc)
            d=self.red(d*dc)
            n=a+self.conj(a,i)
        return canonical(extract(n),2*extract(d))
    def resolve(self,blocks):
        M=Counter()
        tab={}
        for E,p in blocks:
            M|=Counter(E)
            tab[E]=self.rem(p.compose(*self.polys)/self.scale**(len(E)-2))
        log('composed',len(tab))
        # Multiply everything by f^2, also for simple-pole-only colors.
        M[15]=2
        D=self.H
        for m,j in sorted(M.items(),key=lambda im:-im[1]):
            if m!=15:D=self.rem(D*self.mm[m]**j)
            powers=[I,self.mm[m],self.mm[m]**2]
            tmp=defaultdict(lambda:R.constant(0))
            for E,p in tab.items():
                i=j-E.count(m)
                if p:tmp[tuple(x for x in E if x!=m)]+=self.rem(p*powers[i]) if i else p
            tab=tmp
        # t^2 from homogenization cancels (t*f)^2 in the common denominator.
        N=self.rem(tab[()]*v**2*(1-v)**2)
        n,d=self.red(N),self.red(D)
        np,dp=self.red(N.derivative(0)),self.red(D.derivative(0))
        fp=self.f.derivative(0)
        log('formed',n.degrees(),d.degrees())
        return self.trace(self.red((np*d-n*dp)*fp-2*self.a*n*d),self.red(self.red(d*fp)**2))
def main(shape,ref=True):
    proj=Project(shape);tab=cache('--rebuild' in sys.argv);log('loaded',len(tab))
    out=dict(shape=[str(shape[0]),str(shape[1]),*([str(a) for a in u] for u in shape[2:])],F=array(proj.curve),colors={})
    previous=json.loads((root/'results/v7curve.json').read_text())['residue_difference_times_sqrt_discriminant']
    f=Fibre((0,1),*shape).mass(15)
    for c in ('S','FFf','FAf','FFF','FFA','FAA'):
        n,d=proj.resolve([(E,p) for a,E,p in tab if c==a])
        check=n(proj.t0)/d(proj.t0)
        if ref:
            fact=f[2]/f.factor()[1][0][0][2]
            assert check==Q(previous[c]['full_permutation_average'])*fact,(c,float(check),float(Q(previous[c]['full_permutation_average'])*fact))
        log(c,n.degree(),d.degree(),float(check),[(p.degree(),j) for p,j in d.factor()[1]])
        out['colors'][c]=dict(R=[array(n),array(d)],value=str(check))
        (root/'build/v8partial.json').write_text(json.dumps(out)+'\n')
    return out
if __name__=='__main__':
    out=main(sample(5))
    (root/'results/v8trace.json').write_text(json.dumps(out,indent=1)+'\n')
