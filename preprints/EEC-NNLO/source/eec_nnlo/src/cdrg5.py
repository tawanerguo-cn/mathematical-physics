"""All three CDR colour coefficients of the finite-J qqbar ggg tree cut.
poly(D,J) returns the covariant gluon sum plus Faddeev-Popov cuts.
Normalization dPi5=(16 pi^2)^3 dPhi5/Phi2, Born 1/4 held fixed, 1/3! included.
No angular measurement or coupling. At finite J this is a polynomial regulator.
"""
from cdrg5_core import *
import gzip,json,time
from collections import defaultdict
from pathlib import Path
from itertools import combinations_with_replacement
from functools import lru_cache

BASE=ROOT/'results'
POLY=BASE/'cdrg5_poly.json'
PACK=BASE/'cdrg5_kernel.json.gz'
C=ctx(5)
NORM=3072
def zero():return C.constant(0)
def grouped_ghost(a,b,k):
    # Sum the colour words of identical spin structures first.
    out=defaultdict(lambda:[0]*6)
    for family,i,(c,w,f,d) in ghost(a,b,k):
        out[w,f,d][i]+=c*(1,1,-1,-1)[family]
    return [((1,*s),v) for s,v in out.items() if any(v)]
def batches():
    for j,b in enumerate(orders):
        yield 'raw',color(0,j),product(tree(orders[0]),tree(b))
    # One ordered assignment (c3,cbar4,g5). Six relabelings at the end.
    data=defaultdict(list)
    for (u,a),(v,b) in product(grouped_ghost(2,3,4),grouped_ghost(3,2,4)):
        wt=tuple(-sum(x*y*color(i,j)[t] for i,x in enumerate(a) for j,y in enumerate(b) if x and y) for t in range(3))
        if any(wt):data[wt].append((u,v))
    for wt,pairs_ in sorted(data.items()):yield 'ghost',wt,pairs_

def raw_rows():
    for tag,w,diags in batches():
        rows=defaultdict(zero)
        for u,v in diags:
            for n,q,d in trace(u,v):rows[d,n]+=q
        for (d,n),q in sorted(rows.items()):
            if q:yield tag,w,d,n,q

@lru_cache(None)
def maps():
    out=[]
    for w in orders:
        h=(0,1,*w)
        out.append(tuple(pairs.index(tuple(sorted((h[i],h[j])))) for i,j in pairs))
    return tuple(out)
def sym(P):
    g=C.gens()
    return sum((P.compose(*(g[j] for j in pi)) for pi in maps()),zero())
def empty():
    return {tag:[[zero() for _ in range(5)] for _ in range(3)] for tag in ['raw','ghost']}
def symall(acc):
    return {tag:[[sym(q) for q in row] for row in arr] for tag,arr in acc.items()}
def add(acc,tag,w,n,q):
    for i,c in enumerate(w):
        if c:acc[tag][i][n]+=c*q
def compact(q):
    assert all(v.q==1 for _,v in q.terms())
    return [[list(map(int,h)),int(v.p)] for h,v in q.terms()]
def unpack(tab):
    return C.from_dict({tuple(h):v for h,v in tab})
def prepare():
    start=time.time();acc=empty()
    powers=Counter();hist=Counter()
    mons=sorted({tuple(ids.count(i) for i in range(10)) for d in (2,3,4) for ids in combinations_with_replacement(range(10),d)})
    idx={k:i for i,k in enumerate(mons)}
    with PACK.open('wb') as fp,gzip.GzipFile(filename='',fileobj=fp,mode='wb',mtime=0,compresslevel=5) as zf:
        def write(row):zf.write((json.dumps(row,separators=(',',':'))+'\n').encode())
        write(mons)
        for i,(tag,w,d,n,q) in enumerate(raw_rows()):
            add(acc,tag,w,n,q)
            powers[tag,n]+=1
            hist[tag,len(d)]+=len(q)
            assert q.total_degree()==len(d)-2
            assert all(c.q==1 for _,c in q.terms())
            vals=[[idx[h],int(c.p)] for h,c in q.terms()]
            write([tag,w,d,n,vals])
            if not i%500:print('rows',i,'dt',time.time()-start,flush=True)
    acc=symall(acc)
    payload=dict(D_powers=[0,1,2,3,4],columns=['FFF','FFA','FAA'],labels=[str(v) for v in C.gens()],
          note='J=1, numerator over norm. Terms [exponent vector, signed integer]. raw plus ghost gives total. D-dimensional Born correction not included.',
          norm=NORM,J=1)
    for tag in acc:
        payload[tag]=[[compact(q) for q in row] for row in acc[tag]]
    payload['total']=[[compact(a+b) for a,b in zip(x,y)] for x,y in zip(acc['raw'],acc['ghost'])]
    POLY.write_text(json.dumps(payload,separators=(',',':'))+'\n')
    print('time',time.time()-start,'bytes',PACK.stat().st_size,'hist',hist,'d',powers,flush=True)
    print('rows by colour and D exponent',[[len(v) for v in row] for row in payload['total']])
def packed():
    if not PACK.exists():prepare()
    with gzip.open(PACK,'rt') as f:
        mons=list(map(tuple,json.loads(next(f))))
        for line in f:
            tag,w,d,n,q=json.loads(line)
            yield tag,w,tuple(d),n,C.from_dict({mons[j]:c for j,c in q})
@lru_cache(None)
def load1():
    if not POLY.exists():prepare()
    obj=json.loads(POLY.read_text())
    assert obj['norm']==NORM
    return {tag:[[unpack(v) for v in row] for row in obj[tag]] for tag in ('raw','ghost')}
def atD(pre,D):
    D=F(D)
    return tuple(sum((v*D**n for n,v in enumerate(row)),zero())/NORM for row in pre)

def regulated(D,J=1):
    """Return (raw_tuple, ghost_tuple) with the same normalization as poly."""
    D=F(D)
    assert isinstance(J,int) and J>=1
    if J==1:return tuple(atD(load1()[tag],D) for tag in ('raw','ghost'))
    @lru_cache(None)
    def G(m):return sum(((1-mass(m))**i for i in range(J)),zero())
    @lru_cache(maxsize=128)
    def weight(d):return prod(G(m) for m in d)
    stacks={tag:[zero() for _ in range(3)] for tag in ['raw','ghost']}
    # Sum all D powers before multiplying the common propagator polynomial.
    key=None;t=zero()
    def push(key,t):
        if key is None or not t:return
        tag,w,d=key
        z=weight(d)*t
        for i,c in enumerate(w):
            if c:stacks[tag][i]+=c*z
    for tag,w,d,n,q in packed():
        if (tag,w,d)!=key:
            push(key,t);t=zero();key=(tag,w,d)
        t+=q*D**n
    push(key,t)
    return tuple(tuple(sym(v)/NORM for v in stacks[tag]) for tag in ('raw','ghost'))
def poly(D,J=1):
    """Return the three ctx(5) polynomials in order FFF, FFA, FAA."""
    r,g=regulated(D,J)
    return tuple(x+y for x,y in zip(r,g))
if __name__=='__main__':
    import resource
    prepare()
    print('peak RSS KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
