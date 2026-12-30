"""Exact z^n log(z)^k coefficients of the CDR three-parton VV in b=-epsilon.

An optional x=u^2 coordinate uses log(2u), u=sqrt(z)/(1+sqrt(1-z)).
The coefficients are rational in the ordered basis (1,zeta2,zeta3,zeta2^2).
"""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
from math import comb
from pathlib import Path
from flint import fmpq_poly as Poly, fmpq_series as Series, fmpq as Q, ctx, arb
import gzip,json
from mpmath import mp
import numpy as np

RES=Path(__file__).resolve().parents[1]/'results'
WORDS=RES/'v20vseries_words.json.gz'
CACHE=RES/'v20vseries_exact.json.gz'
COLORS=('FFF','FFA','FAA','FFf','FAf','Fff','S')
POWERS=(-4,-3,-2,-1,0)
BASIS=('1','zeta2','zeta3','zeta2^2')

@lru_cache(None)
def archive():
    q=json.loads(gzip.decompress(WORDS.read_bytes()))
    assert tuple(q['constants'][:4])==BASIS and tuple(q['colors'])==COLORS
    assert all(not x and not y for key,n,x,y in q['stats'])
    assert all(sha256((RES/p).read_bytes()).hexdigest()==h for p,h in q['sha256'].items())
    return {(n,c):[(tuple(w),m,Poly([Q(str(t))for t in p]))for w,m,p in v]for n,c,v in q['rows']}

def iterated(N):
    """J_{a w}, for du/u, u du/(1-u^2), u du/(1+u^2), du/(1+u^2)."""
    kern=[Poly([1]),Poly([0,0]+[1 if j%2==0 else 0 for j in range(N-1)]),
          Poly([0,0]+[(-1)**(j//2)if j%2==0 else 0 for j in range(N-1)]),
          Poly([0]+[(-1)**(j//2)if j%2==0 else 0 for j in range(N)])]
    @lru_cache(None)
    def obtain(w):
        if not w:return (Poly([1]),)
        a=w[0];tail=obtain(w[1:])
        P=[Poly()for _ in range(1+len(tail))]
        for k in reversed(range(len(tail))):
            rhs=tail[k]if not a else kern[a].mul_low(tail[k],N+1)
            if rhs[0]:P[k+1]+=rhs[0]/(k+1)
            P[k]=(rhs-(k+1)*P[k+1]).right_shift(1).integral()
        while len(P)>1 and not P[-1]:P.pop()
        return tuple(P)
    return obtain

def numerator(nmax,block=None):
    """P_{b,c,k,j}(x) up to x^(nmax+5); x^0,...,x^3 cancel exactly."""
    if nmax< -1:raise ValueError('n must be >= -1')
    N=2*(nmax+5)
    obtain=iterated(N)
    out={}
    for (n,col),items in (archive()if block is None else block).items():
        t=defaultdict(Poly)
        for w,j,p in items:
            assert j<4
            for k,a in enumerate(obtain(w)):
                t[k,j]+=p.mul_low(a,N+1)
        for (k,j),p in t.items():
            if not p:continue
            assert not any(p[h] for h in range(1,len(p),2))
            assert not any(p[h] for h in range(0,8,2)),(n,col,k,j,str(p.truncate(8)))
            out[n,col,k,j]=Poly(p.coeffs()[::2])
    obtain.cache_clear()
    return out

def convert(num,nmax,coordinate='z'):
    """Return polynomials whose coefficient i stands for power i-1."""
    if coordinate not in ('z','x'):raise ValueError('coordinate must be z or x=u^2')
    prec=nmax+2
    old=ctx.cap
    try:
        ctx.cap=prec+1
        x=Series([0,1])
        if coordinate=='z':
            # z V = 4 x V/(1+x)^2 and L = log(z)/2+log(1+x).
            d=4/((1-x)**8*(1+x)**4)
            h=(1+x).log()
            log=[Series([1]),h]
            for i in range(2,6):log.append(log[-1]*h)
            inverse=(4*x/(1+x)**2).reversion()
        else:d=1/((1-x)**8*(1+x)**2)
        t=defaultdict(Poly)
        for (b,col,k,j),p in num.items():
            val=(Series(p.right_shift(4).coeffs())*d)
            if coordinate=='x':t[b,col,k,j]+=Poly(val.coeffs()).truncate(prec)
            else:
                for q in range(k+1):
                    t[b,col,q,j]+=Poly((val*log[k-q]).coeffs()).truncate(prec)*Q(comb(k,q),2**q)
        if coordinate=='x':return dict(t)
        return {key:Poly(Series(v.coeffs())(inverse).coeffs()).truncate(prec)for key,v in t.items()if v}
    finally:ctx.cap=old

def generate(nmax,coordinate='z'):
    return convert(numerator(nmax),nmax,coordinate)

def qvalue(q):
    return mp.mpf(int(q.p))/int(q.q)
def evaluate_rows(rows,z,nmax,coordinate='z',digits=32):
    with mp.workdps(digits+14):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError('open angle required')
        x=z/(1+mp.sqrt(1-z))**2
        r,L=(z,mp.log(z))if coordinate=='z'else(x,mp.log(4*x)/2)
        const=(mp.one,mp.zeta(2),mp.zeta(3),mp.zeta(2)**2)
        val=np.full((5,7),mp.zero,dtype=object)
        for (b,c,k,j),p in rows.items():
            y=mp.zero
            for q in reversed(p.truncate(nmax+2).coeffs()):y=r*y+qvalue(q)
            val[b+4,COLORS.index(c)]+=const[j]*L**k*y/r
        return val

def save(nmax=192):
    """Cache exact rational rows up to nmax in both coordinates, inclusive."""
    num=numerator(nmax)
    tables={}
    for key in ('z','x'):
        rows=convert(num,nmax,key)
        assert len(rows)==116 and all(0<=k<=4 for b,c,k,j in rows)
        tables[key]=[[*t,str(p.denom()),[str(i)for i in p.numer().coeffs()]]
                     for t,p in sorted(rows.items())]
    doc=dict(scope='Open dz, Born normalization, b=-epsilon. Each row [b,color,k,j,den,num] represents num[n+1]/den times log^k times BASIS[j].',
             coordinates=dict(z='z^n log(z)^k',x='x^n (log(4*x)/2)^k, x=z/(1+sqrt(1-z))^2'),
             nmin=-1,nmax=nmax,colors=COLORS,powers=POWERS,basis=BASIS,
             sha256={WORDS.name:sha256(WORDS.read_bytes()).hexdigest()},tables=tables)
    CACHE.write_bytes(gzip.compress(json.dumps(doc,separators=(',',':')).encode(),compresslevel=4,mtime=0))
    _saved.cache_clear()
    print('saved',nmax,CACHE.stat().st_size,flush=True)

@lru_cache(2)
def _saved(coordinate):
    from flint import fmpz_poly,fmpz
    info=json.loads(gzip.decompress(CACHE.read_bytes()))
    assert tuple(info['basis'])==BASIS and tuple(info['powers'])==POWERS
    if sha256(WORDS.read_bytes()).hexdigest()!=info['sha256'][WORDS.name]:
        raise ValueError('rebuild the exact series after changing the word table')
    return info['nmax'],{(b,c,k,j):Poly(fmpz_poly([int(t)for t in a]),fmpz(d))
                        for b,c,k,j,d,a in info['tables'][coordinate]}

def table(nmax=192,coordinate='z'):
    """Return a dict {(b_power,color,log_power,basis_index): fmpq_poly}.

    Look up power n at polynomial index n+1. Absent rows vanish identically.
    """
    if coordinate not in ('z','x')or nmax< -1:raise ValueError('z or x required, n >= -1')
    if CACHE.exists():
        m,rows=_saved(coordinate)
        if m>=nmax:return {key:p.truncate(nmax+2)for key,p in rows.items()}
    return generate(nmax,coordinate)

def coefficient(n,b_power=None,color=None,log_power=None,coordinate='z'):
    """Exact fmpq array in axes [5 b powers,7 colors,5 logs,4 constants].

    Supplying a specific b power, color or log power drops that axis.
    """
    if not isinstance(n,int)or n< -1:raise ValueError('integer n >= -1 required')
    a=np.full((5,7,5,4),Q(0),dtype=object)
    for (b,c,k,j),p in table(n,coordinate).items():
        a[b+4,COLORS.index(c),k,j]=p[n+1]
    return a[tuple(slice(None)if v is None else axis.index(v)for v,axis in
                   zip((b_power,color,log_power),(POWERS,COLORS,tuple(range(5)))))]
def evaluate(z,nmax=192,coordinate='z',digits=35):
    """Truncated sum in the same b/color ordering as v20vv.evaluate."""
    return evaluate_rows(table(nmax,coordinate),z,nmax,coordinate,digits)

@lru_cache(None)
def word_bound(w):
    if not w:return (1,)
    tail=word_bound(w[1:])
    a=[0]*(len(tail)+1)
    for k in reversed(range(len(a))):
        const=(tail[k-1]if k and not w[0]else 0)
        regular=(tail[k]+(k+1)*a[k+1]if k<len(tail)else 0)
        a[k]=max(const,regular)
    return tuple(a)

@lru_cache(None)
def norms():
    return row_norms(archive())
def row_norms(block):
    v={}
    for t,row in block.items():
        r=[Q(0)for i in range(6)]
        for w,z,p in row:
            # Bounds for 1,zeta2,zeta3,zeta2^2 are 1,2,2,3.
            h=sum(map(abs,p.coeffs()),Q(0))*(1,2,2,3)[z]
            for k,b in enumerate(word_bound(w)):r[k]+=h*b
        v[t]=r
    return v

def _tail(y,L,nmax,coordinate,majorants=None):
    """Cauchy estimate on the complex circle with target real logarithm fixed."""
    from flint import arb_poly
    if nmax< -1 or coordinate not in ('z','x'):raise ValueError
    R=max((1+y)/2,arb(1)-arb(6 if coordinate=='z'else 9)/(nmax+16))
    if not y<R<1:raise ArithmeticError('increase working precision')
    if coordinate=='z':
        x=R/(1+(1-R).sqrt())**2
        L=L.abs_upper()-(1-x).log()
        bound=4**5*((1+(1+R).sqrt())/2)**20/(1-R)**4
    else:
        x=R
        L=L.abs_upper()
        bound=1/((1-R)**6*(1-R**2)**2)
    # F=z^5 V or x^5 V. First omitted regular degree nmax+6.
    h=bound/(1-x.sqrt())*(y/R)**(nmax+6)/(1-y/R)/y**5
    out=np.full((5,7),arb(0),dtype=object)
    for (b,c),a in (norms()if majorants is None else majorants).items():
        out[b+4,COLORS.index(c)]=(h*arb_poly(a)(L)).abs_upper()
    return out

def enclose(z,nmax=192,coordinate='z',digits=50,details=False,*,rows=None,majorants=None):
    """Arb enclosure of the full VV, including an analytic truncation bound."""
    from flint import arb_poly
    if rows is None:rows=table(nmax,coordinate)
    elif majorants is None:raise ValueError('must supply matching majorants for external rows')
    with ctx.workdps(digits):
        z=arb(str(z))
        if not 0<z<1:raise ValueError('open angle required')
        x=z/(1+(1-z).sqrt())**2
        y,L=(z,z.log()/2)if coordinate=='z'else(x,(4*x).log()/2)
        cx=(arb(1),arb(2).zeta(),arb(3).zeta(),arb(2).zeta()**2)
        out=np.full((5,7),arb(0),dtype=object)
        logy=2*L if coordinate=='z'else L
        for (b,c,k,j),p in rows.items():
            out[b+4,COLORS.index(c)]+=arb_poly(p)(y)*logy**k*cx[j]/y
        rem=_tail(y,L,nmax,coordinate,majorants)
        ball=np.array([[v+arb(0,t)for v,t in zip(a,b)]for a,b in zip(out,rem)],dtype=object)
        return dict(sum=out,tail=rem,total=ball)if details else ball

def iterate(z,b_power,nmax=192,coordinate='z',digits=40,*,rows=None):
    """Yield (n,7-vector) for one b Laurent coefficient, n=-1,...,nmax.

    The n-th vector already includes z^n and all log powers. Use sum_row()
    or mp.fsum at sufficient working precision to accumulate the vectors.
    """
    if b_power not in POWERS:raise ValueError('b_power must be in -4,...,0')
    if rows is None:rows=table(nmax,coordinate)
    with mp.workdps(digits+12):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError('open angle required')
        x=z/(1+mp.sqrt(1-z))**2
        r,L=(z,mp.log(z))if coordinate=='z'else(x,mp.log(4*x)/2)
        const=(mp.one,mp.zeta(2),mp.zeta(3),mp.zeta(2)**2)
        active=[(COLORS.index(c),L**k*const[j],p)for (b,c,k,j),p in rows.items()if b==b_power]
        power=1/r
    for n in range(-1,nmax+1):
        with mp.workdps(digits+12):
            val=np.full(7,mp.zero,dtype=object)
            for c,w,p in active:val[c]+=qvalue(p[n+1])*w
            val*=power
            power*=r
        yield n,val
def sum_row(z,b_power,nmax=192,coordinate='z',digits=40,*,rows=None):
    if rows is None:rows=table(nmax,coordinate)
    if b_power not in POWERS:raise ValueError('b_power must be in -4,...,0')
    active={k:p for k,p in rows.items()if k[0]==b_power}
    return evaluate_rows(active,z,nmax,coordinate,digits)[b_power+4]

if __name__=='__main__':save()
