"""All RV Feynman-parameter densities in v and eps, with physical propagators.
Conventions: v4loop. Divide output by (eps-1) and restore Gamma(eps)*cos(pi eps).
"""
from v7energy import *
from v4moments import load,files,unpack
import gzip
R=fmpq_mpoly_ctx.get(('v','e'))
V,E=R.gens()
D=4-2*E
def pol(p):return R.from_dict({(i,0):a for i,a in enumerate(p.coeffs()) if a})
def split(p):
    d=defaultdict(list)
    for (i,j),a in p.terms():
        i,j=int(i),int(j)
        if len(d[j])<=i:d[j].extend([Q(0)]*(i+1-len(d[j])))
        d[j][i]=a
    return {k:P(t) for k,t in d.items()}
def param(m):
    w=[2,3,5,7,11][:len(m)]
    return [Q(i,sum(w)) for i in w]
class Sector:
    def __init__(self,F,m,lam):
        self.F=F;self.m=m;self.lam=lam
        assert m[0]==0 and all((i&j)==i for i,j in zip(m,m[1:]))
        assert len(lam)==len(m) and sum(lam)==1 and min(lam)>0
        self.a=len(m)-2
        self.phi=sum(lam[i]*lam[j]*F.mass(m[i]^m[j]) for i,j in combinations(range(len(m)),2))
        assert self.phi
        T=[sum(y for p,y in zip(m,lam) if p>>j&1) for j in range(4)]
        s=self.s=[pol(F.s[p]) for p in F.edges]
        self.B=[sum(x*T[i]*T[j] for x,(i,j) in zip(s,F.edges))]
        self.B.extend(-sum(x*T[i+j-k] for x,(i,j) in zip(s,F.edges) if k in (i,j)) for k in range(4))
        self.hat=pol(self.phi)
        self.cache={}
    def tensor(self,b,j=0):
        if (b,j) in self.cache:return self.cache[b,j]
        r=self.a-j;assert r>=-1
        poch=R.constant(1) if r==-1 else (E-1)*prod((E+t for t in range(r)),start=R.constant(1))
        y=poch*prod((x**k for x,k in zip(self.B,b) if k),start=R.constant(1))
        a,*l=b
        if a:
            y+=self.hat*self.tensor((a-1,*l),j+1)*a*(a-1+2-E+sum(l))/(j+1)
        for s,(i,k) in zip(self.s,self.F.edges):
            if l[i] and l[k]:
                u=l.copy();u[i]-=1;u[k]-=1
                y+=self.hat*self.tensor((a,*u),j+1)*s*l[i]*l[k]/(j+1)
        self.cache[b,j]=y
        return y
def readrows(src):
    obj=load(files[src]);scale=Q(*obj.get('multiplier',[1,1]))
    tab=defaultdict(list);raw=Counter()
    for c,ext,m,ts in obj['rows']:
        if m[-1].bit_count()<2:continue
        # group raw trace powers of dimension and s, keeping loop indices separate
        q=defaultdict(lambda:defaultdict(Q))
        for x in ts:
            w,d,e,b=unpack(x)
            assert sum(e)+sum(b)==len(ext)+len(m)-3
            q[b,e][d]+=scale*w
        row=[(b,e,tuple(sorted(d.items()))) for (b,e),d in q.items()]
        tab[tuple(m)].append((c,tuple(sorted(ext)),row))
        raw[c]+=len(ts)
    return tab,raw
def calc(F,tab):
    s=[pol(F.s[p]) for p in F.edges]
    @lru_cache(None)
    def mon(e):return prod((x**a for x,a in zip(s,e) if a),start=R.constant(1))
    @lru_cache(None)
    def dim(d):return sum(D**j*x for j,x in d)
    @lru_cache(None)
    def factor(e,d):return mon(e)*dim(d)
    for m,rows in tab.items():
        out=defaultdict(lambda:defaultdict(P))
        sec=Sector(F,m,param(m))
        for c,ext,ts in rows:
            poly=defaultdict(lambda:R.constant(0))
            for b,e,d in ts:poly[b]+=factor(e,d)
            num=pol(U**2)*sum(x*sec.tensor(b) for b,x in poly.items())
            den=F.H**2*sec.phi**sec.a*prod(F.masslist[x] for x in ext)
            addfrac(out[c],split(num),den)
        yield m,sec.phi,out
def save(src,pairs=None):
    t=time.time();tab,raw=readrows(src);print(src,raw,len(tab),round(time.time()-t,1),flush=True)
    snap={'src':src,'terms':dict(raw),'pairs':{}}
    for pair in pairs or terms(4):
        F=Fibre(pair,*sample(4));cases=[];tally=Counter()
        for m,phi,out in calc(F,tab):
            tally['complex' if phi.degree()==2 and phi.discriminant()<0 else 'real']+=1
            for c,y in out.items():
                for (f,j,k),p in y.items():
                    if p and j and not f[0]*sum(f):tally['end%d'%j]+=1
            cases.append([m,list(map(str,phi.coeffs())),{c:encode(y) for c,y in out.items()}])
        snap['pairs']['%d%d'%pair]=cases
        print(src,pair,len(cases),tally,round(time.time()-t,2),flush=True)
    name='v7energy_'+src+'.json.gz'
    if pairs:name='test_'+name
    with (root/('results' if not pairs else 'build')/name).open('wb') as fp,gzip.GzipFile(filename='',fileobj=fp,mode='wb',mtime=0) as z:
        z.write(json.dumps(snap,sort_keys=True,separators=(',',':')).encode())
if __name__=='__main__':
    for src in sys.argv[1:]:save(src)
