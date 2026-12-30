"""UV-renormalized, IR-unsubtracted three-parton VV, open-angle dz at a^3.

evaluate(z, digits=18) returns 5 x 7 mpmath values, powers of b=-eps first.
enclose(z, digits=18) returns the corresponding Arb balls. Decimal inputs are
interpreted through str(z). The GPL series includes the geometric tail bound.
"""
from __future__ import annotations
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from math import ceil
import gzip
import json
import mpmath as mp
import numpy as np
from flint import arb,acb,arb_poly,acb_poly,ctx

POWERS = (-4,-3,-2,-1,0)
COLORS = ('FFF','FFA','FAA','FFf','FAf','Fff','S')
ROOT = Path(__file__).resolve().parents[1]

@lru_cache(None)
def archive():
    with gzip.open(ROOT/'results'/'v20vv_gpl.json.gz','rt',encoding='utf-8') as src:
        data = json.load(src)
    op_rows = {('operator',n,c) for n in POWERS
               for c in COLORS[:3 if n==-4 else 5 if n==-3 else 6]}
    remainder_rows = {('qqg'+p,0,c) for p in ('012','021','102','120','201','210')
                      for c in 'SABCDEF'} | {('ggg',0,'ggg')}
    expected = op_rows | remainder_rows
    rows = data['rows']
    if len(rows)!=len(expected) or {tuple(row[:3]) for row in rows}!=expected:
        raise ValueError('incomplete or duplicated bare VV blocks')
    return data

def _unshuffle(w):
    """Remove one trailing zero. Equal insertions carry their multiplicity."""
    t = w[:-1]
    others = []
    same = 0
    for i in range(len(t)+1):
        v = t[:i]+(0,)+t[i:]
        if v==w:
            same += 1
        else:
            others.append(v)
    return t,others,same

def _regular_closure(words):
    used = set()
    seen = set()
    def add(w):
        if not w or w in seen:
            return
        seen.add(w)
        if w[-1]==0:
            t,other,m = _unshuffle(w)
            add(t)
            for v in other:
                add(v)
        else:
            used.add(w)
            add(w[1:])
    for w in words:
        add(w)
    return sorted(used,key=lambda w:(len(w),w))

def _gpl(words,poles,target,N,complex_path=False):
    """Real segment from zero, with nonzero poles off the closed segment.

    At each step expand at the current center with |dt/(center-p)| <= 1/2.
    For |c_n| <= M 2^-n in the suffix, the integrated product has the same
    bound since at positive order n the geometric sum has n terms and the
    primitive divides by n. At a leading origin pole use c'_n=c_n/n.
    The omitted tail at the end of the scaled step is at most M 2^-N.
    """
    words = set(words)
    regular = _regular_closure(words)
    R,poly = (acb,acb_poly) if complex_path else (arb,arb_poly)
    zero,one = R(0),R(1)
    values = {():one}
    values.update({w:zero for w in regular})
    used = set(w[0] for w in regular)
    x = arb(0)
    while regular:
        origin = x.is_zero()
        distances = [abs(x-poles[k]).lower() for k in used if k or not origin]
        step = min(distances)*arb(63)/128
        last = target-x < step
        dt = target-x if last else step.mid()
        kernels = {}
        for k in used:
            if origin and k==0:
                continue
            r = dt/(poles[k]-x)
            if not abs(r) <= arb(1)/2:
                raise ArithmeticError('GPL step too large, increase precision')
            c = -r
            terms = []
            for j in range(N):
                terms.append(c)
                c = c*r
            kernels[k] = poly(terms)
        cap = max(v.abs_upper() for v in values.values())
        error = arb(0,cap*arb((1,-N)))
        if complex_path:
            error = acb(error,error)
        coeff = {():poly([one])}
        for w in regular:
            tail = coeff[w[1:]]
            if origin and w[0]==0:
                derivative = tail.right_shift(1)
            else:
                derivative = (tail*kernels[w[0]]).truncate(N)
            coeff[w] = derivative.integral()+values[w]
            values[w] = coeff[w](one)+error
        if last:
            break
        x += dt
    logt = target.log()
    def solve(w):
        if w not in values:
            t,other,m = _unshuffle(w)
            values[w] = (solve(t)*logt-sum((solve(v) for v in other),zero))/m
        return values[w]
    return {w:solve(w) for w in words}

@lru_cache(None)
def _plans():
    data = archive()
    edges = {}
    for kind,obj in data['bases'].items():
        e = [[] for _ in obj['basis']]
        for i,j,k,c in obj['edges']:
            e[i].append((j,k,c))
        edges[kind] = e
    allwords = set()
    seen = set()
    def visit(kind,i,w):
        if (kind,i,w) in seen:
            return
        seen.add((kind,i,w))
        allwords.add(w)
        for j,k,c in edges[kind][i]:
            visit(kind,j,(k,)+w)
    for kind,n,ch,records in data['rows']:
        for a,row in enumerate(records):
            if a:
                for i,k,l,id_ in row:
                    visit(kind,i,(a,))
    assert max(map(len,allwords))<=5 and all(w[-1]!=0 for w in allwords)
    return edges,allwords

def _boundary(s,N):
    """Evaluate the pure factors at the fold (s0,s1,s2)=(u^2,m,m)."""
    data = archive()
    bases = data['bases']
    logs = [v.log() for v in s]
    out = {}
    li = []
    for i,j in data['ratios']:
        den = s[j] if j<3 else s[(i+1)%3]*s[(i+2)%3]
        x = -s[i]/den
        li.extend(x.polylog(n) for n in range(1,5))
    def factors(args,basis):
        result = []
        for word in basis:
            v = arb(1)
            for i in word:
                v *= args[i]
            result.append(v)
        return result
    out['operator'] = factors(logs+li,bases['operator']['basis'])
    dilog = [(1-v).polylog(2) for v in s]
    D = []
    for a in range(3):
        b = (a+1)%3
        D.append(dilog[a]+dilog[b]+logs[a]*logs[b]-arb.pi()**2/6)
    out['ggg'] = factors(logs+D,bases['ggg']['basis'])
    states = [(tuple(h),tuple(g)) for h,g in bases['qqg012']['basis']]
    H = {h for h,g in states}
    G = {g for h,g in states}
    one,zero = arb(1),arb(0)
    @lru_cache(None)
    def hg(i,j):
        y,z = s[i],s[j]
        h = _gpl(H,[zero,one],z,N)
        g = _gpl(G,[zero,one,one-z,-z],y,N)
        return [h[a]*g[b] for a,b in states]
    for kind in bases:
        if kind.startswith('qqg'):
            out[kind] = hg(min(1,int(kind[3])),min(1,int(kind[4])))
    return out

def _rational(u):
    @lru_cache(None)
    def factors(a,b,c,d):
        return u**a*(u-1)**b*(u+1)**c*(1+u*u)**d
    @lru_cache(None)
    def poly(coeff):
        return arb_poly(list(coeff))(u)
    return [acb(poly(tuple(re)),poly(tuple(im)))/(n*factors(*e))
            for e,n,re,im in archive()['coefficients']]

def _parts(z,N):
    u = z.sqrt()/(1+(1-z).sqrt())
    T = (1+u*u)/2
    s = (u*u,1-T,1-T)
    r = 1/z
    q = (r-1).sqrt()
    poles = [acb(0),acb(1),acb(r),acb(1,q),acb(1,-q)]
    edges,words = _plans()
    gp = _gpl(words,poles,T,N,True)
    boundary = _boundary(s,N)
    rational = _rational(u)
    pi2,zeta3 = arb.pi()**2,arb(3).zeta()
    const = {(i,j):pi2**i*zeta3**j for i in range(3) for j in range(2)}
    @lru_cache(None)
    def primitive(kind,i,w):
        # Integral of F_i(t) dG(w;t), by integration by parts.
        v = gp[w]*boundary[kind][i]
        for j,k,c in edges[kind][i]:
            v -= c*primitive(kind,j,(k,)+w)
        return v
    op = np.full((5,7),arb(0),dtype=object)
    rem = defaultdict(lambda:arb(0))
    for kind,power,ch,records in archive()['rows']:
        total = arb(0)
        for a,row in enumerate(records):
            for i,k,l,j in row:
                v = primitive(kind,i,(a,)) if a else boundary[kind][i]
                term = rational[j]*v
                if a<3 and not term.imag.contains(0):
                    raise ArithmeticError('real GPL channel has an imaginary part')
                total += (2 if a==3 else 1)*term.real*const[k,l]
        if kind=='operator':
            op[power+4,COLORS.index(ch)] = total
        else:
            rem[ch] += total
    primitive.cache_clear()
    if set(rem)!=set('ABCDEFS')|{'ggg'}:
        raise ValueError('incomplete three-parton remainder table')
    A,B,C,D,E,F = (rem[ch] for ch in 'ABCDEF')
    transformed = np.array([8*C,-4*B-8*C,2*(A+B+C),-8*E,4*(D+E),8*F,rem['S']+rem['ggg']],dtype=object)
    full = op.copy()
    full[-1] = full[-1]+transformed
    return dict(total=full,operator=op,remainder=transformed,qqg=rem['S'],ggg=rem['ggg'])

def enclose(z,digits=18,details=False):
    """Enclose every coefficient to absolute radius below 10^-digits."""
    if not isinstance(digits,int) or digits<1:
        raise ValueError('digits must be a positive integer')
    x = str(z)
    with ctx.workdps(max(len(x)+16,32)):
        a = arb(x)
        if not 0<a<1:
            raise ValueError('open angle 0<z<1 required')
        guard = max(1,ceil(float((-min(a,1-a).log()/arb(10).log()).upper())))
    for extra in (0,20,60):
        dps = digits+16+6*guard+extra
        N = ceil(3.322*(dps-4))
        with ctx.workdps(dps):
            result = _parts(arb(x),N)
            observed = [*result['total'].flat,*result['operator'].flat,*result['remainder'],
                        result['ggg'],result['qqg']]
            if all(v.is_finite() and v.rad()<arb(10)**(-digits) for v in observed):
                result.update(workdigits=dps,order=N)
                return result if details else result['total']
    raise ArithmeticError('requested absolute radius was not reached')

def evaluate(z,digits=18):
    """5x7 array of mp.mpf midpoints. For rigorous input/output use enclose()."""
    r = enclose(z,digits,details=True)
    with mp.workdps(r['workdigits']):
        return np.array([[mp.mpf(v.mid()) for v in row] for row in r['total']],dtype=object)

if __name__=='__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('z')
    parser.add_argument('--digits',type=int,default=18)
    opt = parser.parse_args()
    r = enclose(opt.z,opt.digits,True)
    print('b=-epsilon', *COLORS)
    for n,row in zip(POWERS,r['total']):
        print(n,*[v.str(r['workdigits']) for v in row])
    print('workdigits',r['workdigits'],'order',r['order'])
