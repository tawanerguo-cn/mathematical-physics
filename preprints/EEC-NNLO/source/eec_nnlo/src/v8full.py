"""Collapsed real-emission kernel before the integration of v and t."""
from v8trace import *
def allblocks():
    tab=defaultdict(lambda:C.constant(0))
    for src in ('RRs','RRq','RRi','RRg'):
        raw=defaultdict(lambda:C.constant(0))
        for c,u,ext,p in rrblocks(src):
            if u(0):raw[c,tuple(sorted(ext))]+=p*u(0)/12
        log(src,len(raw))
        for perm in permutations(range(5)):
            masks=[sum(1<<perm[i] for i in range(5) if m>>i&1) for m in range(32)]
            maps=[C.gen(edges.index(tuple(sorted((perm[i],perm[j]))))) for i,j in edges]
            for (c,ext),p in raw.items():
                if p:tab[c,tuple(sorted(masks[m] for m in ext))]+=p.compose(*maps)
        log('combined',len(tab),sum(map(len,tab.values())))
    return [(c,E,p) for (c,E),p in sorted(tab.items()) if p]
def cached(allnew=False):
    f=root/'build/v8full.gz'
    if allnew or not f.exists():
        tab=allblocks()
        with gzip.open(f,'wt',compresslevel=1) as file:
            for c,E,p in tab:
                file.write(json.dumps([c,E,[[str(a),''.join(map(str,e))] for e,a in p.terms()]])+'\n')
        return tab
    with gzip.open(f,'rt') as file:
        return [(c,tuple(E),C.from_dict({tuple(map(int,e)):Q(a) for a,e in terms})) for c,E,terms in map(json.loads,file)]
class Full(Project):
    def clear(self,blocks):
        M=Counter()
        tab={}
        for E,p in blocks:
            M|=Counter(E)
            tab[E]=(p.compose(*self.polys)/self.scale**(len(E)-2))%self.g
        log('substituted',len(tab))
        D=self.H
        for m,j in sorted(M.items(),key=lambda im:(self.mm[im[0]].degrees()[1],self.mm[im[0]].degrees()[0],-im[1])):
            D=(D*self.mm[m]**j)%self.g
            powers=[I,self.mm[m],self.mm[m]**2]
            tmp=defaultdict(lambda:R.constant(0))
            for E,p in tab.items():
                i=j-E.count(m)
                if p:tmp[tuple(x for x in E if x!=m)]+=(p*powers[i])%self.g if i else p
            tab=tmp
        N=tab[()]*v**2*(1-v)**2*t**2
        log('common denominator',N.degrees(),D.degrees())
        dc=self.conj(D,1)
        A=(N*dc)%self.g
        B=(D*dc)%self.g
        A=(A+self.conj(A,1))/2
        assert A.degrees()[1]==B.degrees()[1]==0
        log('trace',A.degrees(),B.degrees())
        g=A.gcd(B)
        A=A/g;B=B/g
        log('simplify',A.degrees(),B.degrees(),len(A),len(B))
        return A,B
def save(A,B,c):
    s=B.leading_coefficient()
    with gzip.open(root/('build/v8full_'+c+'.gz'),'wt',compresslevel=1) as f:
        json.dump([[[int(i),int(k),str(w)] for (i,j,k),w in (m/s).terms()] for m in (A,B)],f)
def read(c):
    with gzip.open(root/('build/v8full_'+c+'.gz'),'rt') as f:
        return [R.from_dict({(i,0,k):Q(a) for i,k,a in p}) for p in json.load(f)]
if __name__=='__main__':
    obj=Full(sample(5));tab=cached('--rebuild' in sys.argv)
    for c in ('S','FFf','FAf','FFF','FFA','FAA'):
        log(c)
        A,B=obj.clear([(E,p) for a,E,p in tab if c==a])
        save(A,B,c)
