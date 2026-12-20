"""Back-to-back y=1-z expansion, b=-epsilon. T4 through b^1 and the UV counterterm."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from functools import lru_cache
from pathlib import Path
from collections import defaultdict
from hashlib import sha256
from flint import fmpq as Q,fmpq_poly as P
from math import comb
import gzip,json,sys,time
import numpy as np
from mpmath import mp
from v20vseries import COLORS,POWERS
from v20vseries_uv import RAW,SRC,FULL_BASIS,assemble
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'results/v20backuv.json.gz'
BASIS=('1','zeta2','zeta3','zeta2^2','zeta5','zeta2*zeta3',
       'zeta2*log2','log2^4','zeta2*log2^2','Li4(1/2)','log2','log2^2','log2^3','zeta3*log2')
def generate(nmax,stored=False,show=False,odd=True):
    """Obtain rational raw polynomials through y^nmax. stored uses local intermediate chart files."""
    import v20backuv_int as I
    import v20backuv_source as V
    nmax=int(nmax)
    if nmax< -1:raise ValueError(nmax)
    if not stored:
        for c in ('L','B','H'):
            V.save(c,2*nmax+int(odd) if c=='L'else nmax)
    assert not any(V.read('H',n)for n in range(-5,0))
    it=defaultdict(lambda:[Q(0)]*(nmax+2))
    odd_terms=[]
    t0=time.monotonic()
    for n in range(-1,nmax+1):
        y=I.coefficient(n)
        for (col,b,k),row in y.items():
            for j,q in row.items():
                it[b,RAW[col],k,BASIS.index(FULL_BASIS[j])][n+1]=Q(str(q))
        if odd:
            t=2*n+1
            d=V.L['L']*V.D['L']**(t-V.MIN['L'])
            odd_terms.append(I.diag_odd(t,d,V.read('L',t)))
        if show:print('coefficient',n,len(it),round(time.monotonic()-t0,2),usage(),flush=True)
    return {k:P(t)for k,t in it.items()if any(t)},odd_terms
def save(nmax,stored=False):
    r,cnt=generate(nmax,stored,True)
    data=dict(scope='T4 raw G_F,G_A,D_q,E_0. b=-epsilon, y=1-z, Born dz, before coupling renormalization. No contact terms.',
        basis=BASIS,colors=RAW,nmax=nmax,powers=[-2,-1,0,1],sha256=sha256(SRC.read_bytes()).hexdigest(),
        odd_reduced_to_zero=dict(first=-1,last=2*nmax+1,step=2,period_keys=cnt),
        rows=[[*k,list(map(str,a.coeffs()))]for k,a in sorted(r.items())])
    tmp=CACHE.with_suffix('.new')
    tmp.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    tmp.replace(CACHE)
    cached.cache_clear()
    return r
@lru_cache(1)
def cached():
    data=json.loads(gzip.decompress(CACHE.read_bytes()))
    assert data['sha256']==sha256(SRC.read_bytes()).hexdigest()
    assert tuple(data['basis'])==BASIS and tuple(data['colors'])==RAW
    return data['nmax'],{(b,c,k,j):P([Q(x)for x in a])for b,c,k,j,a in data['rows']}
def conformal(rows,nmax):
    """w=(sqrt(1+3y)-sqrt(1-y))/(sqrt(1+3y)+sqrt(1-y)), y=w/(1-w+w^2)."""
    from flint import ctx,fmpq_series as S
    cap=ctx.cap
    try:
        ctx.cap=nmax+3
        w=S([0,1]);d=1-w+w*w
        y=w/d
        h=-d.log()
        powers=[S([1])]
        for _ in range(4):powers.append(powers[-1]*h)
        u=defaultdict(P)
        for (b,c,k,j),p in rows.items():
            v=d*S(p.coeffs())(y)
            for a in range(k+1):
                u[b,c,a,j]+=P((v*powers[k-a]).coeffs()).truncate(nmax+2)*comb(k,a)
        return {k:v for k,v in u.items()if v}
    finally:ctx.cap=cap
def table(nmax=32,tree=False,coordinate='y'):
    """Keys (b power, color name, log(y) power, constant index), polynomial index n+1."""
    if not isinstance(nmax,int)or nmax< -1:raise ValueError('integer nmax >= -1 required')
    if CACHE.exists()and nmax<=cached()[0]:
        t={k:v.truncate(nmax+2)for k,v in cached()[1].items()}
    else:t=generate(nmax)[0]
    if not tree:t=assemble(t)
    if coordinate not in ('y','w'):raise ValueError(coordinate)
    r={k:v for k,v in t.items()if v}
    return r if coordinate=='y'else conformal(r,nmax)
def coefficient(n,b_power=None,color=None,log_power=None,*,tree=False,coordinate='y'):
    colors=RAW if tree else COLORS
    powers=(-2,-1,0,1)if tree else POWERS
    a=np.full((len(powers),len(colors),6,len(BASIS)),Q(0),dtype=object)
    for (b,c,k,j),p in table(n,tree,coordinate).items():
        a[powers.index(b),colors.index(c),k,j]=p[n+1]
    return a[tuple(slice(None)if v is None else axis.index(v)for v,axis in
                   zip((b_power,color,log_power),(powers,colors,tuple(range(6)))))]
def constants():
    l=mp.log(2);z=mp.zeta(2);u=mp.zeta(3)
    return (mp.one,z,u,z*z,mp.zeta(5),z*u,z*l,l**4,z*l*l,mp.polylog(4,mp.mpf('.5')),l,l*l,l**3,u*l)
def evaluate(z,nmax=32,digits=40,rows=None,*,tree=False,coordinate='y'):
    """UV has axes b^(-4:0), seven colors. Raw tree has axes four channels, b^(-2:1)."""
    with mp.workdps(digits+20):
        v=1-mp.mpf(str(z))
        if not 0<v<1:raise ValueError('open angle required')
        if coordinate=='w':
            v=4*v/(mp.sqrt(1+3*v)+mp.sqrt(1-v))**2
        elif coordinate!='y':raise ValueError(coordinate)
        D=constants();log=mp.log(v)
        if rows is None:rows=table(nmax,tree,coordinate)
        a=np.full((4,4)if tree else(5,7),mp.zero,dtype=object)
        for (b,c,k,j),p in rows.items():
            r=p.truncate(nmax+2)
            if not r:continue
            x=mp.polyval([int(t)for t in reversed(r.numer().coeffs())],v)
            h=(RAW.index(c),b+2)if tree else(b+4,COLORS.index(c))
            a[h]+=D[j]*log**k*x/v/int(r.denom())
        return a
def tree(z,nmax=32,digits=40,coordinate='y'):
    return evaluate(z,nmax,digits,tree=True,coordinate=coordinate)
def weighted(z,nmax=32,degree=10,*,tree=False,digits=40):
    """Expand (1-w)^degree times T4 or UV before truncating, then undo the factor."""
    if not isinstance(degree,int)or degree<0:raise ValueError('degree must be nonnegative')
    weight=P([1,-1])**degree
    rows={k:p.mul_low(weight,nmax+2)for k,p in table(nmax,tree,'w').items()}
    with mp.workdps(digits+20):
        z=mp.mpf(str(z))
        if not 0<z<1:raise ValueError('open angle required')
        omw=2*mp.sqrt(z)/(mp.sqrt(4-3*z)+mp.sqrt(z))
        return evaluate(z,nmax,digits,rows,tree=tree,coordinate='w')/omw**degree
if __name__=='__main__':
    save(int(sys.argv[1]),'--stored'in sys.argv)

