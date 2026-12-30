"""Exact back-to-back expansion of the UV-renormalized three-body VV.

The expansion variable is y=1-z. The open density is per dz. The Laurent
parameter is b=-epsilon. No distributions or four-body UV are included.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb
from pathlib import Path
from hashlib import sha256
import gzip,json
import numpy as np
from mpmath import mp
from flint import fmpq as Q,fmpq_poly as P,fmpz_poly,fmpz
from v20vseries import RES,COLORS,POWERS
BASIS=('1','zeta2','zeta3','zeta2^2','zeta5','zeta2*zeta3')
WORDS=RES/'v20backvv_words.json.gz'
CACHE=RES/'v20backvv.json.gz'
@lru_cache(None)
def source():
    r=json.loads(gzip.decompress(WORDS.read_bytes()))
    assert all(sha256((RES/p).read_bytes()).hexdigest()==h for p,h in r['sha256'].items())
    assert r['parity']=={'0':5126}
    return [(b,c,tuple(w),j,k,P([Q(t)for t in p]))for b,c,w,j,k,p in r['rows']]
def iterated(N):
    """Series of J_w, with pure-zero words ln(v)^k/k!."""
    inv=[Q(comb(2*i,i),4**i)for i in range(N//2+1)]
    K=[P([1]),P([int(i>0 and not i%2)for i in range(N+1)]),
        P([i%2 for i in range(N+1)]),P([inv[i//2]if i%2 else 0 for i in range(N+1)])]
    @lru_cache(None)
    def word(w):
        if not w:return (P([1]),)
        a=w[0];t=word(w[1:])
        poly=[P()for _ in range(len(t)+1)]
        for k in range(len(t)-1,-1,-1):
            g=t[k]if not a else K[a].mul_low(t[k],N+1)
            if g[0]:poly[k+1]+=g[0]/(k+1)
            poly[k]=(g-(k+1)*poly[k+1]).right_shift(1).integral()
        while len(poly)>1 and not poly[-1]:poly.pop()
        return tuple(poly)
    return word
def den(n,p):
    x=[Q(1)]
    for i in range(1,n+1):x.append(x[-1]*Q(8+2*i+p,2*i))
    return P(x)
def generate(nmax):
    if not isinstance(nmax,int)or nmax< -1:raise ValueError('nmax >= -1 required')
    h=nmax+4;N=2*h
    word=iterated(N);pre=defaultdict(P)
    for b,c,w,j,p,k in source():
        for l,f in enumerate(word(w)):
            pre[b,c,l,j,p]+=k.mul_low(f,N+1)
    word.cache_clear()
    D=[den(h,p)for p in (0,1)]
    R=defaultdict(P)
    for (b,c,l,j,p),k in pre.items():
        if not k:continue
        assert not any(k.coeffs()[1::2])
        R[b,c,l,j]+=P(k.coeffs()[::2]).mul_low(D[p],h+1)
    out={}
    for key,k in R.items():
        if not k:continue
        assert not any(k.truncate(3).coeffs()),(key,k.truncate(3))
        out[key]=k.right_shift(3)/Q(2**key[2])
    return out

def save(nmax=192):
    r=generate(nmax)
    a=dict(scope='UV-renormalized three-body VV alone, Born-normalized open dz. b=-epsilon. y=1-z.',
        format='Each row [b,color,log_power,basis_index,den,num] represents num[n+1]/den times y^n log(y)^log_power.',
        nmin=-1,nmax=nmax,basis=BASIS,colors=COLORS,powers=POWERS,
        sha256=sha256(WORDS.read_bytes()).hexdigest(),
        rows=[[*key,str(p.denom()),list(map(str,p.numer().coeffs()))]for key,p in sorted(r.items())])
    CACHE.write_bytes(gzip.compress(json.dumps(a,separators=(',',':')).encode(),compresslevel=4,mtime=0))
    stored.cache_clear()
    print('saved',nmax,len(r),CACHE.stat().st_size,max(k for b,c,k,j in r),flush=True)
@lru_cache(1)
def stored():
    a=json.loads(gzip.decompress(CACHE.read_bytes()))
    assert a['sha256']==sha256(WORDS.read_bytes()).hexdigest()
    assert tuple(a['basis'])==BASIS and tuple(a['colors'])==COLORS
    return a['nmax'],{(b,c,k,j):P(fmpz_poly([fmpz(i)for i in x]),fmpz(d))for b,c,k,j,d,x in a['rows']}
def table(nmax=192):
    if nmax< -1:raise ValueError('nmax >= -1 required')
    if CACHE.exists():
        n,r=stored()
        if nmax<=n:return {t:p.truncate(nmax+2)for t,p in r.items()}
    return generate(nmax)
def coefficient(n,b_power=None,color=None,log_power=None):
    """Return rational coefficients, axes b=-4..0, color, log=0..5, basis."""
    a=np.full((5,7,6,6),Q(0),dtype=object)
    for (b,c,k,j),p in table(n).items():a[b+4,COLORS.index(c),k,j]=p[n+1]
    return a[tuple(slice(None)if v is None else axis.index(v)for v,axis in
                   zip((b_power,color,log_power),(POWERS,COLORS,tuple(range(6)))))]
def evaluate(z,nmax=192,digits=35,rows=None):
    with mp.workdps(digits+16):
        if rows is None:rows=table(nmax)
        y=mp.one-mp.mpf(str(z))
        if not 0<y<1:raise ValueError('0<z<1 required')
        E=mp.log(y)
        cst=[mp.one,mp.zeta(2),mp.zeta(3),mp.zeta(2)**2,mp.zeta(5),mp.zeta(2)*mp.zeta(3)]
        a=np.full((5,7),mp.zero,dtype=object)
        for (b,c,l,j),p in rows.items():
            r=p.truncate(nmax+2)
            if not r:continue
            val=mp.polyval([int(t)for t in reversed(r.numer().coeffs())],y)
            a[b+4,COLORS.index(c)]+=cst[j]*E**l*val/y/int(r.denom())
        return a
@lru_cache(1)
def norm():
    from v20vseries import word_bound
    a=defaultdict(lambda:[Q(0)]*6)
    for b,c,w,j,p,k in source():
        r=sum(map(abs,k.coeffs()),Q(0))*(1,2,2,3,2,3)[j]
        for i,z in enumerate(word_bound(w)):a[b,c][i]+=r*z
    return a
def enclose(z,nmax=192,digits=70,details=False):
    from flint import arb,arb_poly,ctx
    rows=table(nmax)
    with ctx.workdps(digits):
        y=arb(1)-arb(str(z))
        if not 0<y<1:raise ValueError('open angle required')
        L=y.log()
        Z2,Z3=arb(2).zeta(),arb(3).zeta()
        zs=(1,Z2,Z3,Z2**2,arb(5).zeta(),Z2*Z3)
        a=np.full((5,7),arb(0),dtype=object)
        for (b,c,k,j),p in rows.items():
            a[b+4,COLORS.index(c)]+=arb_poly(p)(y)*L**k*zs[j]/y
        R=max((1+y)/2,1-arb(7)/(nmax+14))
        if not y<R<1:raise ArithmeticError('increase precision')
        h=(y/R)**(nmax+5)/(1-y/R)/y**4/(1-R.sqrt())/(1-R)**5/(1-R).sqrt()
        eps=np.full((5,7),arb(0),dtype=object)
        for (b,c),q in norm().items():eps[b+4,COLORS.index(c)]=(h*arb_poly(q)(abs(L)/2)).abs_upper()
        full=np.array([[v+arb(0,r) for v,r in zip(A,B)]for A,B in zip(a,eps)],dtype=object)
        return dict(sum=a,tail=eps,total=full)if details else full
if __name__=='__main__':
    from v20rfseven_guard import install
    import sys
    install(950)
    save(int(sys.argv[1])if len(sys.argv)>1 else 192)
    print(coefficient(-1,-4,'FFF'))
    print(coefficient(0,0,'FFF'))

