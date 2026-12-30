"""Exact projection of the matched three-body term. See derivations/v20hard.md."""
from collections import defaultdict
from fractions import Fraction as Q
import gzip
import hashlib
from itertools import permutations
import json
from time import perf_counter

import sympy as sp
from flint import fmpq
import v20vv as vv
import v20vv_source as op
import v20vv_build as reduce

ROOT = vv.ROOT
SRC = ROOT/'results'/'v20virt.json'
RAW = ROOT/'results'/'v20vv_gpl.json.gz'
DST = ROOT/'results'/'v20hard_gpl.json.gz'
SYMBOLS = sp.symbols('A B H Z2 Z3 Z4 hF hA hF1 hA1 hF2 hA2')
A,B,H,Z2,Z3,Z4,*HS = SYMBOLS

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def entries():
    """Recombine the separate local terms with arbitrary independent hard series."""
    tab = json.loads(SRC.read_text(encoding='utf-8'))
    assert tuple(tab['colors'])==op.COLS and tuple(tab['powers'])==vv.POWERS
    symbols = {str(x):x for x in SYMBOLS}
    def parse(expr):
        return sp.Poly(sp.sympify(expr,locals=symbols),*SYMBOLS,domain=sp.QQ)
    def matrix(kind):
        vals = tab['terms'][kind]
        assert len(vals)==5 and all(len(v)==6 for v in vals)
        return [[parse(e) for e in row] for row in vals]
    parts = {key:matrix(key) for key in ('soft','collinear','overlap','rv3','rr3','vv','sum_no_catani')}
    for i in range(5):
        for j in range(6):
            d = {k:v[i][j] for k,v in parts.items()}
            assert d['soft']+d['collinear']-d['overlap']==d['rv3']
            net = d['rv3']+d['rr3']+d['vv']
            assert net==d['sum_no_catani']
            assert i==4 or net.is_zero
            assert all(net.degree(x)<=0 for x in HS[2:])
            assert all(sum(p[6:])<=1 for p,_ in net.terms())
    return parts

def hard_series():
    """[eps^j] T_eps h(eps), with the common overall C_F stripped."""
    S = 2*op.F+op.C
    J0 = op.C*(op.ly+op.lz)+(2*op.F-op.C)*op.lw-3*op.F
    V = []
    for a,b in zip(op.interference(0,1),op.interference(1,0)):
        V.append((a+b)/2+(V[-1] if V else 0))
    full = (V[2]-J0*op.tree[1],V[3],V[4])
    return [[v.subs({'F':1,'C':0}),v.subs({'F':0,'C':1})] for v in full]

def expand(rows,hs):
    """Restore T3(b), undo division by T3(b) in h, and multiply by M(-b)."""
    gs = [op.ly,op.lz,op.lw,op.p/6,op.u,op.p**2/90]
    parts = []
    for row in rows:
        coeff = [op.RING.constant(0) for _ in range(7)]
        for expr,mon in zip(row,[op.F**2,op.F*op.C,op.C**2,op.F*op.f,op.C*op.f,op.f**2],strict=True):
            for e,q in expr.terms():
                assert sum(e[6:])<=1
                k = 0 if not sum(e[6:]) else 1+e[6:].index(1)
                term = mon*fmpq(int(q.p),int(q.q))
                for x,j in zip(gs,e):
                    if j:
                        term *= x**j
                coeff[k] += term
        parts.append(coeff)
    # In b^n, the coefficient of h_j is the shifted coefficient of h_0.
    # Hence multiplying the entire series by T3(b) needs no rational 1/T3.
    r = []
    for n,c in enumerate(parts):
        t = op.tree[0]*c[0]
        if n:
            t -= op.tree[1]*parts[n-1][0]
        for k in (0,1):
            for j in range(3):
                assert c[1+k+2*j]==(parts[n-j][1+k] if n>=j else 0)
                if n>=j:
                    t += (-1)**j*hs[j][k]*c[1+k+2*j]
        r.append(t)
    m,p,u = op.ly+op.lz+op.lw,op.p,op.u
    phase = [1,m,m**2/2-p/12,m**3/6-p*m/12+u/3,m**4/24-p*m**2/24+u*m/3+p**2/1440]
    return [sum(phase[n-j]*r[j] for j in range(n+1)) for n in range(5)]

def matched():
    parts = entries()
    hs = hard_series()
    # Compare the VV term *before* cancellation at all five Laurent orders,
    # including the signs of the odd orders and the d-dimensional measure.
    raw = expand(parts['vv'],hs)
    assert raw==op.sources()
    rv,rr = (expand(parts[key],hs) for key in ('rv3','rr3'))
    full = [x+y+z for x,y,z in zip(raw,rv,rr,strict=True)]
    assert all(x==0 for x in full[:-1])
    assert full==expand(parts['sum_no_catani'],hs)
    return full[-1]

def project(poly):
    acc = defaultdict(lambda:defaultdict(Q))
    perms = list(permutations(range(3)))
    maps = {perm:[op.permute(i,perm) for i in range(39)] for perm in perms}
    for e,c in poly.terms():
        e = tuple(map(int,e))
        col = op.COLS[op.COL_EXP.index(e[:3])]
        w = tuple(i for i,m in enumerate(e[14:]) for _ in range(m))
        assert reduce.opname(w)+2*e[3]+3*e[4]<=4
        assert all(i<3 or op.decode(i)[-1]<=2 for i in w)
        ex = tuple(e[5+i]-e[8+i] for i in range(3))+tuple(-v for v in e[11:14])
        for perm in perms:
            powers = [0]*6
            for i,j in enumerate(perm+tuple(k+3 for k in perm)):
                powers[j] = ex[i]
            word = tuple(sorted(maps[perm][i] for i in w))
            acc[col][tuple(powers),word,e[3],e[4]] -= 4*Q(int(c.p),int(c.q))
    return {ch:[(e,w,c,k,l) for (e,w,k,l),c in row.items() if c] for ch,row in acc.items()}

def basis_for(src):
    used = {word for terms in src.values() for _,word,*_ in terms}
    for n in range(4,0,-1):
        for w in list(used):
            if reduce.opname(w)==n:
                used.update(t for t,k,c in op.dlog(w))
    basis = sorted(used,key=lambda w:(reduce.opname(w),w))
    index = {v:i for i,v in enumerate(basis)}
    edges = defaultdict(int)
    for i,w in enumerate(basis):
        for tail,k,c in op.dlog(w):
            for j,q in enumerate(reduce.ggg.FACT[k]):
                edges[i,index[tail],j] += c*q
    out = [(i,j,k,c) for (i,j,k),c in edges.items() if c]
    assert all(i>j for i,j,k,c in out)
    return dict(basis=basis,edges=out),index

def make():
    start = perf_counter()
    src = project(matched())
    basis,index = basis_for(src)
    co = {}
    rows = []
    for col in op.COLS:
        records = reduce.records(reduce.summarize_terms(src[col],index,basis['edges']),co)
        rows.append(['operator',0,col,records])
        print(col,len(src[col]),len(co),round(perf_counter()-start,2),flush=True)
    # Reuse only Catani 20 + 11, G20 and the three-gluon box square.
    # No raw operator record or unused rational coefficient is copied.
    raw = vv.archive()
    for kind,n,ch,tbl in raw['rows']:
        if kind=='operator':
            continue
        rec = []
        for row in tbl:
            out = []
            for i,k,l,j in row:
                ex,d,re,im = raw['coefficients'][j]
                val = (tuple(ex),d,tuple(re),tuple(im))
                out.append([i,k,l,co.setdefault(val,len(co))])
            rec.append(out)
        rows.append([kind,n,ch,rec])
    assert len(rows)==6+6*7+1
    data = {k:v for k,v in raw.items() if k not in ('rows','bases','coefficients')}
    data.update(scope='Born dz a^3 matched 3-body vv + rv3 + rr3, Catani and singlets included',
                sha256={SRC.name:sha(SRC),RAW.name:sha(RAW)},
                checks=['rv3=soft+collinear-overlap','vv+rv3+rr3=sum_no_catani',
                        'poles=0 for independent h series','VV restored T3 and phase equals v20vv_source',
                        'second cancellation after T3, phase and h restoration'],
                bases={**raw['bases'],'operator':basis},rows=rows,coefficients=list(co))
    content = json.dumps(data,separators=(',',':'),default=int).encode('utf-8')
    DST.write_bytes(gzip.compress(content,mtime=0))
    print('functions',len(co),'blocks',len(rows),'bytes',DST.stat().st_size,
          'terms',sum(len(row) for *_,rec in rows for row in rec),round(perf_counter()-start,2))

if __name__=='__main__':
    make()
