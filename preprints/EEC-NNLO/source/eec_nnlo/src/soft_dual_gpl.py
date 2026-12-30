"""All-angle coefficient of the isolated soft-1 artefact, finite GPL form."""
from mpmath import mp
from collections import defaultdict
from itertools import permutations
from functools import lru_cache
from amplitude_gpl import partial_factory,FACT
from math import factorial
from soft_dual import ROOT,angle
import json
def reduce(z):
    r=1/z
    poles=(mp.zero,mp.one,r,1+mp.j*mp.sqrt(r-1),1-mp.j*mp.sqrt(r-1))
    fac=(mp.one,1-r,-mp.one,-mp.one,r,mp.one)
    log=[{():v} for v in (mp.log(z),mp.log(1-z),0,0,0,0)]
    for i in range(6):
        for j,x in enumerate(FACT[i]):
            if x:log[i][(j,)]=x
    def add(*rows):
        g=defaultdict(int)
        for n,d in rows:
            for k,v in d.items():g[k]+=n*v
        return {k:v for k,v in g.items() if v}
    def mul(a,b):
        g=defaultdict(int)
        for i,x in a.items():
            for j,y in b.items():
                g[i+j]+=x*y
                if i and j:g[j+i]+=x*y
        return g
    T=1/(1+mp.sqrt(1-z))
    partial=partial_factory(poles)
    # Exact integral of rational letter powers times G_word. Insertion by parts.
    @lru_cache(None)
    def ibp(i,n,word):
        if n==-1:return {(i,)+word:mp.one}
        root=poles[i] if i>=0 else mp.zero
        B={word:(T-root)**(n+1)/(n+1)}
        if not word:B[()]-=(-root)**(n+1)/(n+1)
        if word:
            e=[0]*5
            e[max(i,0)]=n+1
            e[word[0]]-=1
            for (j,k),v in partial(tuple(e)).items():
                B=add((1,B),(-v/mp.mpf(n+1),ibp(j,k,word[1:])))
        return B
    final=defaultdict(int)
    for d,e,f in permutations(range(3)):
        a,b=f+3,d+3
        h=add((-mp.mpf(10)/9,{():1}),(mp.mpf(2)/3,log[f]))
        Z=add((1,log[e]),(-1,log[a]),(-1,log[b]))
        hZ=mul(h,Z)
        for n,k,l,j,B in [(-2,0,0,0,h),(2,1,-2,0,h),(2,1,0,-2,h),
                           (-1,0,-1,1,h),(-1,0,1,-1,h),(-1,0,-1,-1,hZ),(-1,2,-1,-1,hZ)]:
            powers=tuple(c+k*FACT[e][i]+l*FACT[a][i]+j*FACT[b][i] for i,c in enumerate((2,2,-3,0,0)))
            C=-n*r**3*fac[e]**k*fac[a]**l*fac[b]**j
            for (i,o),v in partial(powers).items():
                assert i!=0 # no initial endpoint poles
                for w,g in B.items():
                    for u,jj in ibp(i,o,w).items():final[u]+=C*v*jj*g
    return T,poles,{k:v for k,v in final.items() if v}

def evaluate(z,digits=25):
    with mp.workdps(digits+24):
        z=mp.mpf(z)
        if not 0<z<1:raise ValueError
        T,p,poly=reduce(z)
        # Frobenius series around t=0 for each fixed word. All nonzero poles have |a|>=1.
        N=int(mp.ceil((digits+16)/(-mp.log10(T))))+20
        @lru_cache(None)
        def g(w):
            if not w:return [[mp.one]]+[[mp.zero]]*N
            if not any(w):return [[mp.zero]*len(w)+[mp.one/factorial(len(w))]]+[[mp.zero]*(len(w)+1)]*N
            t=g(w[1:]);D=len(t[0])
            a=w[0]
            out=[[mp.zero]*D]
            y=[mp.zero]*D
            for n in range(1,N+1):
                y=[(y[i]-t[n-1][i])/p[a] for i in range(D)] if a else t[n][:]
                b=y[:]
                for k in reversed(range(D)):b[k]=(b[k]-((k+1)*b[k+1] if k+1<D else 0))/n
                out.append(b)
            return out
        def evalword(w):
            L=mp.log(T);s=0
            for v in reversed(g(w)):s=s*T+mp.polyval(v[::-1],L)
            return s
        v=mp.fsum(c*evalword(w) for w,c in poly.items())
        assert abs(v.imag)<mp.mpf(10)**-digits
        return v.real,N,len(poly)
if __name__=='__main__':
    mp.dps=42
    rows=[]
    for x in (ROOT/'data/nine_z.txt').read_text().split():
        v,n,k=evaluate(x,22)
        err=abs(v-angle(x))
        print(x,mp.nstr(v,24),n,k,mp.nstr(err,6),flush=True)
        rows.append(dict(z=x,gpl=str(v),degree=n,words=k,abs_error=str(err)))
        assert err<mp.mpf('1e-20')
    (ROOT/'results/soft_dual_gpl.json').write_text(json.dumps(rows,indent=2)+'\n')
