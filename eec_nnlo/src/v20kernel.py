"""Euler polynomials and exact CDR contractions for a fixed detector pair.
Supports, sources, and all dimension dependent factors use b=-epsilon.
This module does not change any v19 checkpoint.
"""
from collections import defaultdict,Counter
from itertools import combinations
from functools import lru_cache
from math import factorial,prod,comb
from pathlib import Path
import gzip,json
import numpy as np
from flint import fmpq as Q, fmpq_mpoly_ctx as Ctx, fmpq_poly as Poly
from v20input import ROOT,results,getlines,perms,edge_relabel,files,load,unpack,edges,colors
from v16geom import factors,supp
from v20sector import subdiv
from v20fan import rays
def polynomials(ext,loop=()):
    """For n=4, R,Y,D,K,(H), with six independent edge sources.
    All variables have positive real support except the formal sources.
    """
    n=2+len(set(ext))+len(loop)
    p=Ctx.get(tuple('p'+str(i) for i in range(n))+
              tuple('s'+str(i) for i in range(6))+('z',))
    g=p.gens()
    x,y=g[:2];t=g[n-len(loop):n];z=g[-1]
    d=dict(zip(sorted(set(ext)),g[2:]))
    w=[]
    for (i,j),v in zip(edges,g[n:]):
        mask=(1<<i)|(1<<j)
        w.append(v+sum(u for m,u in d.items()if m&mask==mask)+sum(
             t[a]*t[b] for a,b in combinations(range(len(t)),2)
             if (loop[a]^loop[b])&mask==mask))
    e,a,b,c,d,l=w
    R=1+x;Y=1+y
    D=1+l*R
    T=D*(1+x*a+b)*(1+x*c+d)
    V=R*(D*e+x*a*c+b*d+l*(x*a+b)*(x*c+d))
    return [R,Y,D,Y*T+y*z*(V-T)]+([sum(t)]if loop else [])
def jets(P,n):
    """Separate source powers without evaluating b or z."""
    Z=Ctx.get(tuple('u'+str(j)for j in range(n))+('z',))
    jet=[]
    for p in P:
        buckets=defaultdict(dict)
        for w,c in p.terms():
            w=tuple(map(int,w))
            buckets[w[n:-1]][w[:n]+w[-1:]]=c
        jet.append({m:Z.from_dict(d)for m,d in buckets.items()})
    return jet
@lru_cache(None)
def routes(channel):
    return list(getlines(channel))
@lru_cache(None)
def sectors_rr():
    return json.loads((results/'v16all.json').read_text(encoding='utf8'))
@lru_cache(None)
def sectors_rv():
    return json.loads(gzip.decompress((results/'v20fans_rv.json.gz').read_bytes()))
@lru_cache(3)
def raw_loop(source):
    return load(files[source])
def family(channel,idx):
    if channel not in ('RR','RV','UV'):raise ValueError(channel)
    e,*args=routes(channel)[idx]
    return Family(channel,e,args[-1],args[0] if len(args)>1 else (),idx)
class Family:
    """One row of the finite external sum, before differentiation."""
    def __init__(self,channel,ext,source,loop=(),idx=None):
        self.cut=channel;self.e=tuple(ext);self.M=tuple(loop);self.idx=idx
        self.rows=source
        self.counts=tuple(self.e.count(v)for v in sorted(set(self.e)))
        self.n=2+int(channel=='RR')+len(self.counts)+len(loop)
        self.ne=10 if channel=='RR' else 6
        self.normalizer=prod(factorial(k-1)for k in self.counts)
        P=factors(self.e) if channel=='RR' else polynomials(self.e,self.M)
        self.s=jets(P,self.n)
        self.zero=(0,)*self.ne
        self.P=[p[self.zero] for p in self.s]
        self.context=self.P[0].context()
        self.DK=tuple((j,m)for j in (2,3)for m in sorted(self.s[j])if any(m))
        u=channel=='UV';q=3 if channel=='RR' else 2
        # Powers x^(base+b*slope) and P^(-power-b*rate).
        self.base=(1,)*(q-1)+(3,)+self.counts+(1,)*len(loop)
        self.slope=(1,)*(q-1)+(2,)+(0,)*(self.n-q)
        self.power=(1,3,-2,3)+((4-len(loop),) if loop else ())
        self.rate=(2 if u else 3,3 if u else 4,-1,2)+((2,) if loop else ())
        self._expand=lru_cache(None)(self._split)
        self._current_loop=None
    def basis(self,again=False):
        if not again and self.idx is not None and self.cut=='RR':
            rec=sectors_rr()[self.idx]
            assert self.e==tuple(rec['masks'])
            return np.array(rec['rays'],dtype=np.int64)
        if not again and self.idx is not None and self.cut=='RV':
            e,M,V=sectors_rv()[self.idx]
            assert self.e==tuple(e)and self.M==tuple(M)
            return np.array(V,dtype=np.int64)
        return rays(self.P)
    def cones(self,V=None):
        if V is None:V=self.basis()
        return subdiv(V,self.P)
    def _split(self,m,start):
        if not any(m):return ((),)
        parts=[]
        for i in range(start,len(self.DK)):
            key=self.DK[i];a=key[1]
            if all(x>=y for x,y in zip(m,a)):
                sub=tuple(x-y for x,y in zip(m,a))
                parts.extend((key,)+tail for tail in self._expand(sub,i))
        return tuple(parts)
    def tree_terms(self,col=None):
        """Return c,b degree,edge source powers,loop powers,extra H degree,weight."""
        for c,j,m,p,q in self.rows:
            if col is None or c==col:
                yield c,j,tuple(map(int,m)),(),0,Q(p,q)
    def loop_terms(self,col=None):
        """Laplacian and shift. Keep an independent orientation flag.
        Reversal of a chain changes L_i to 1-L_i for legs in the final mask.
        """
        nt=len(self.M)
        # Ring of six edges, nt Schwinger parameters, b
        C=Ctx.get(tuple('q'+str(i)for i in range(7+nt)))
        g=C.gens();S=g[:6];U=g[6:-1];b=g[-1];D=4+2*b
        zero=C.constant(0)
        for rev in (0,1):
            q=self.M[-1]
            L=[sum((u for i,u in enumerate(U) if ((self.M[i]^(q*rev))>>j)&1),zero)
               for j in range(4)]
            Z=sum(s*L[i]*L[j] for (i,j),s in zip(edges,S))
            Y=[-sum(s*L[i+j-k] for (i,j),s in zip(edges,S) if k in (i,j))for k in range(4)]
            groups=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
            for src,index,pi,rv,c in self.rows:
                if rv!=rev or (col is not None and col!=c):continue
                obj=raw_loop(src)
                coef=Q(*obj.get('multiplier',[1,1]))
                color,e,chain,raw=obj['rows'][index]
                assert colors[c]==color
                p=perms[pi];ind=edge_relabel(p)
                P=tuple(p.index(i)for i in range(4))
                I=tuple(ind.index(i)for i in range(6))
                for r in raw:
                    w,d,x,E=unpack(r)
                    a=tuple(x[i]for i in I)
                    W=(E[0],)+tuple(E[1+i]for i in P)
                    # Accumulate in powers of dimension, substitute D only once below.
                    groups[c][W][a+(0,)*nt+(int(d),)]+=coef*Q(w)
            for c,gs in sorted(groups.items()):
                tab={a:C.from_dict(dict(v)).compose(*g[:-1],D)for a,v in gs.items()}
                m=0
                while tab:
                    nxt=defaultdict(lambda:zero)
                    P=zero
                    for E,w in tab.items():
                        if not w:continue
                        a,*h=E
                        P=P+w*Z**a*prod(y**k for y,k in zip(Y,h) if k)
                        if a:
                            nxt[(a-1,*h)]+=w*a*(a-1+D/2+sum(h))/(m+1)
                        for (i,j),s in zip(edges,S):
                            if h[i] and h[j]:
                                v=h.copy();v[i]-=1;v[j]-=1
                                nxt[(a,*v)]+=w*s*h[i]*h[j]/(m+1)
                    for t,w in P.terms():
                        t=tuple(map(int,t));x=t[:6];v=t[6:-1]
                        assert sum(x)==len(self.e)+nt-3-m
                        yield c,t[-1],x,v,2*m+sum(v),w
                    m+=1;tab=nxt
    def terms(self,col=None):
        if not self.M:return self.tree_terms(col)
        if self._current_loop is None or self._current_loop[0]!=col:
            self._current_loop=(col,tuple(self.loop_terms(col)))
        return iter(self._current_loop[1])
    def expanded(self,col=None,terms=None):
        """Factorized Laurent input. No sector or source polynomial is discarded."""
        if terms is None:terms=self.terms(col)
        for c,j,m,v,d,w in terms:
            u=(*self.base[:self.n-len(v)],*(x+1 for x in v))
            t=(-1)**sum(m)*w*prod(factorial(i)for i in m)/self.normalizer
            for factors in self._expand(m,0):
                i=sum(k==2 for k,p in factors);l=len(factors)-i
                beta=(*self.power[:2],i-2,l+3)+((self.power[4]+d,)if self.M else ())
                coef=t/prod(factorial(i)for i in Counter(factors).values())
                yield c,j,i,l,coef,u,beta,factors
    def scale(self,b,z,mp):
        """Phase, couplings (T4 only for UV), and Jacobian."""
        h=1+b;eta=3+2*b
        k=2 if self.cut=='UV' else 3
        a=mp.exp(-k*mp.euler*b)*mp.gamma(eta)/(h*mp.gamma(h)*mp.gamma(3+(3 if k==2 else 4)*b))
        return a*(z*(1-z))**b*(mp.cospi(b) if self.M else mp.mpf('.5'))
    def direct(self,b,z,X,mp,col=None,terms=None):
        """Unintegrated Euler kernel, for checking the polynomial realization."""
        assert len(X)==self.n
        @lru_cache(None)
        def value(k,m):
            return evalpoly(self.s[k][m],(*X,z),mp)
        P=[value(i,self.zero)for i in range(len(self.P))]
        T=defaultdict(list)
        for c,j,i,l,w,u,v,F in self.expanded(col,terms):
            a=mp.mpf(str(w))*b**j*fall(2+b,i)*fall(-3-2*b,l)
            a*=prod(value(*k)for k in F)
            a*=prod(x**(r+s*b)for x,r,s in zip(X,u,self.slope))
            a/=prod(x**(r+s*b)for x,r,s in zip(P,v,self.rate))
            T[c].append(a)
        scale=self.scale(b,z,mp)
        return {k:scale*mp.fsum(v)for k,v in T.items()}
def fall(x,n):return prod(x-j for j in range(n))
def evalpoly(f,X,mp):
    return mp.fsum(mp.mpf(str(v))*prod(x**int(j)for x,j in zip(X,m) if j) for m,v in f.terms())
