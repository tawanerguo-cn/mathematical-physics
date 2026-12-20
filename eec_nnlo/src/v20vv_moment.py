"""Endpoint Taylor-log series and regulated angular moments of the VV b^0 term."""
from collections import defaultdict
from functools import lru_cache
from math import factorial
from time import perf_counter
from pathlib import Path
import json
import argparse
from flint import arb,acb,arb_poly,acb_poly,arb_series,ctx
import v20vv as vv
from v20vv_source import dlog
from amplitude_qqg import deltas

# Residues ordered by u, u-1, u+1, u-i, u+i.
UV = ((2,0,0,0,0),(0,1,1,0,0),(0,1,1,0,0),(0,1,1,0,0),(0,0,0,1,1),(0,0,0,1,1))
LAYERS = ('FFF','FFA','FAA','FFf','FAf','Fff','Sqqg','Sggg')
WEIGHTS = {'M0':(0,1,1),'M1':(1,0,1),'C':(1,1,6)}
D = (10,8,8,2)

def _dg(kind,basis,i):
    if kind=='operator':
        for tail,k,c in dlog(tuple(basis[i])):
            yield basis.index(list(tail)),k,c
    elif kind=='ggg':
        mon = basis[i]
        for r,a in enumerate(mon):
            tail = mon[:r]+mon[r+1:]
            if a<3:
                yield basis.index(tail),a,1
            else:
                k,l = a-3,(a-2)%3
                for x,y in [(k,l),(l,k)]:
                    j = basis.index(sorted(tail+[x]))
                    yield j,y,1
                    yield j,x+3,-1
    else:
        perm = tuple(map(int,kind[3:]))
        order = perm+tuple(i+3 for i in perm)
        for (h,g),k,c in deltas(tuple(tuple(w) for w in basis[i])):
            if k!=6:
                yield basis.index([list(h),list(g)]),order[k],c

@lru_cache(None)
def joint_edges(kind):
    """Flat u-connection for F_i(T) and K_{a,i}, a=1..4. Slot 0 denotes F."""
    M = json.loads((vv.ROOT/'results'/'amplitude_angle.json').read_text(encoding='utf-8'))['difference_residues']
    basis = vv.archive()['bases'][kind]['basis']
    A = vv._plans()[0][kind]
    edges = {}
    for i in range(len(basis)):
        B = list(_dg(kind,basis,i))
        for a in range(5):
            row = defaultdict(int)
            def add(slot,j,v,m):
                for k,c in enumerate(v):
                    row[slot,j,k] += c*m
            for j,k,c in B:
                add(a,j,UV[k],c)
            if a:
                add(0,i,M[5][a],1)
                add(0,i,M[0][a],-1)
                for j,b,c in A[i]:
                    add(a,j,M[5][b],-c)
                    add(a,j,M[a][b],c)
                    if b:
                        add(b,j,M[0][a],c)
                        add(b,j,M[a][b],-c)
            edges[a,i] = [(slot,j,k,c) for (slot,j,k),c in row.items() if c]
            assert all(j<i or (j==i and slot==0 and a>0) for slot,j,k,c in edges[a,i])
    return edges

def source_rows():
    rows = defaultdict(lambda:defaultdict(list))
    for kind,n,ch,records in vv.archive()['rows']:
        if n!=0:
            continue
        if kind=='operator':
            factors = [(ch,1)]
        elif kind=='ggg':
            factors = [('Sggg',1)]
        else:
            factors = dict(A=[('FAA',2)],B=[('FFA',-4),('FAA',2)],
                           C=[('FFF',8),('FFA',-8),('FAA',2)],
                           D=[('FAf',4)],E=[('FFf',-8),('FAf',4)],
                           F=[('Fff',8)],S=[('Sqqg',1)])[ch]
        for a,row in enumerate(records):
            for i,k,l,j in row:
                for col,c in factors:
                    rows[kind][a,i].append((col,c*(2 if a==3 else 1),k,l,j))
    return rows

def closure(kind,rows):
    deps = set()
    def add(key):
        if key in deps:
            return
        deps.add(key)
        for b,j,k,c in joint_edges(kind)[key]:
            add((b,j))
    for key in rows:
        add(key)
    return sorted(deps,key=lambda key:key[::-1])

def anchor(sources,N):
    """Boundary data from the angle GPLs at u=1/2, z=16/25."""
    edges = vv._plans()[0]
    words = set()
    seen = set()
    def visit(kind,i,w):
        if (kind,i,w) in seen:
            return
        seen.add((kind,i,w))
        words.add(w)
        for j,b,c in edges[kind][i]:
            visit(kind,j,(b,)+w)
    for kind,rows in sources.items():
        for a,i in closure(kind,rows):
            if a:
                visit(kind,i,(a,))
    T = arb(5)/8
    p = (acb(0),acb(1),acb(25)/16,acb(1,arb(3)/4),acb(1,-arb(3)/4))
    gp = vv._gpl(words,p,T,N,True)
    F = vv._boundary((arb(1)/4,arb(3)/8,arb(3)/8),N)
    @lru_cache(None)
    def K(kind,i,w):
        if not w:
            return acb(F[kind][i])
        v = gp[w]*F[kind][i]
        for j,b,c in edges[kind][i]:
            v -= c*K(kind,j,(b,)+w)
        return v
    out = {kind:{(a,i):K(kind,i,(a,) if a else ()) for a,i in closure(kind,rows)}
           for kind,rows in sources.items()}
    K.cache_clear()
    return out

def _tail_ball(err):
    e = arb(0,err)
    return acb(e,e)

def _kernel(side,N):
    poles = (acb(0),acb(1),acb(-1),acb(0,1),acb(0,-1))
    out = []
    for p in poles:
        r = 2*(1-p) if side else 2*p
        if r.is_zero():
            out.append(None)
        else:
            f = 1/r
            assert f.abs_upper()<=arb(1)/2
            x = -f
            coeff = [acb(0)]
            for j in range(1,N+1):
                coeff.append(x)
                x *= f
            out.append(acb_poly(coeff))
    return out

def _solve(key,edge,sol,limits,boundary,kernel,N):
    """A regular singular system, ordered by increasing weight.

    limits[i][k] bounds sup_n 2^n |[t^n log(t)^k]V_i|. At each order n>=1
    the RHS has at most n terms for a fixed edge, cancelled by division by n.
    """
    d = max((len(sol[a,j]) for a,j,p,c in edge),default=0)
    P = [acb_poly() for _ in range(d+1)]
    M = [arb(0)]*(d+1)
    zero = acb(0)
    for k in reversed(range(d+1)):
        rhs = [acb_poly() for _ in range(5)]
        bound = arb(0)
        for a,j,p,c in edge:
            if k<len(sol[a,j]):
                rhs[p] += c*sol[a,j][k]
                bound += abs(c)*limits[a,j][k]
        r = acb_poly()
        for b,h in enumerate(rhs):
            if len(h):
                r += h if kernel[b] is None else (h*kernel[b]).truncate(N+1)
        if k<d:
            P[k+1] += r[0]/(k+1)
            M[k+1] = max(M[k+1],P[k+1][0].abs_upper())
            r -= (k+1)*P[k+1]
            bound += (k+1)*M[k+1]
        P[k] = r.right_shift(1).integral()
        M[k] = bound.abs_upper()
    P[0] += boundary-P[0](acb(1))+_tail_ball(M[0]*arb((1,-N)))
    M[0] = max(M[0],P[0][0].abs_upper())
    while len(P)>1 and not len(P[-1]):
        P.pop()
        M.pop()
    assert len(P)<=6
    sol[key] = P
    limits[key] = M

def _multipliers(side):
    half = arb(1)/2
    u = acb_poly([1,-half] if side else [0,half])
    @lru_cache(None)
    def mon(a,b,c,d):
        return u**(D[0]-a)*(u-1)**(D[1]-b)*(u+1)**(D[2]-c)*(u*u+1)**(D[3]-d)
    @lru_cache(None)
    def multiple(j):
        ex,n,re,im = vv.archive()['coefficients'][j]
        assert all(a>=b for a,b in zip(D,ex))
        p = acb_poly(re)+acb(0,1)*acb_poly(im)
        return p(u)*mon(*ex)*(arb(1)/n)
    return multiple

def numerator(sources,side,N,initial,verbose=False):
    # Common denominator u^10 (1-u^2)^8 (1+u^2)^2.
    polys = {c:[acb_poly() for k in range(6)] for c in LAYERS}
    bounds = {c:[arb(0) for k in range(6)] for c in LAYERS}
    mult = _multipliers(side)
    const = {(k,l):arb.pi()**(2*k)*arb(3).zeta()**l for k in range(3) for l in range(2)}
    kernel = _kernel(side,N)
    for kind,rows in sources.items():
        t0 = perf_counter()
        sol = {}
        limits = {}
        edges = joint_edges(kind)
        for key in closure(kind,rows):
            _solve(key,edges[key],sol,limits,initial[kind][key],kernel,N)
            if key not in rows:
                continue
            coeff = defaultdict(acb_poly)
            for c,m,k,l,j in rows[key]:
                coeff[c] += mult(j)*(m*const[k,l])
            for c,p in coeff.items():
                norm = sum((v.abs_upper()*(1<<j) for j,v in enumerate(p.coeffs())),arb(0))
                for h,vector in enumerate(sol[key]):
                    polys[c][h] += (vector*p).truncate(N+1)
                    bounds[c][h] += norm*limits[key][h]
        if verbose:
            print('side',side,kind,'states',len(sol),'sec',round(perf_counter()-t0,2),flush=True)
    mult.cache_clear()
    return {c:[arb_poly([x.real for x in p.coeffs()]) for p in polys[c]] for c in LAYERS},bounds

def _weights(side,name,N):
    """Smooth weight, including |dz/dt| and removing t^-m explicitly."""
    i,j,c = WEIGHTS[name]
    a,b,h = 9-2*i,7-2*j,5+2*i+2*j
    factor = 4*c*4**i
    # l^1 norm of Taylor coefficients with weight R^n.
    R = arb(7)/4
    m = b if side else a
    t = arb_poly([0,1])
    if side:
        den = (1-arb('0.5')*t)**a*(1-arb('0.25')*t)**b*(2-t+arb('0.25')*t*t)**h
        norm = factor/((1-R/2)**a*(1-R/4)**b*2**h*(1-R/arb(8).sqrt())**(2*h))
        logp = [(2,[1,-arb('0.25')]),(-2,[2,-1,arb('0.25')])]
    else:
        factor *= 2**a
        den = (1-arb('0.25')*t*t)**b*(1+arb('0.25')*t*t)**h
        norm = factor/(1-R**2/4)**(b+h)
        logp = [(-2,[1,0,arb('0.25')])]
    old = ctx.cap
    try:
        ctx.cap = N+1
        w = arb_poly((factor/arb_series(den.coeffs(),prec=N+1)).coeffs())
        logratio = sum(k*arb_poly(arb_series(p,prec=m).log().coeffs()) for k,p in logp)
    finally:
        ctx.cap = old
    reg = (side==0 and name=='M0') or (side==1 and name=='M1')
    L = [(logratio**(k+1)).truncate(m) if reg else arb_poly() for k in range(6)]
    return m,w,norm*R**(-N)/(R-1),L

def _integrals(polys,bounds,side,name,N):
    m,w,tail,L = _weights(side,name,N)
    vals,corrections,principal = {},{},{}
    for c in polys:
        fp,shift,err = arb(0),arb(0),arb(0)
        pp = []
        for k,p in enumerate(polys[c]):
            a = (p*w).truncate(N+1)
            pp.append([a[j] for j in range(m)])
            sign = (-1)**k
            fp += sum((a[j]/(j+1-m)**(k+1) for j in range(N+1) if j+1!=m),arb(0))*sign*factorial(k)
            shift += sign*(a*L[k])[m-1]/(2**(k+1)*(k+1))
            err += bounds[c][k]*tail*factorial(k)/(N+2-m)**(k+1)
        vals[c] = fp+shift+arb(0,err)
        corrections[c] = shift
        principal[c] = pp
    return vals,corrections,principal

def _pointcheck(polys,bounds,side,t,N):
    u = 1-t/2 if side else t/2
    den = u**10*(1-u*u)**8*(1+u*u)**2
    values = {}
    for c in LAYERS:
        out = arb(0)
        for k,p in enumerate(polys[c]):
            err = bounds[c][k]*(t/2)**(N+1)/(1-t/2)
            out += (p(t)+arb(0,err))*t.log()**k
        values[c] = out/den
    return values

def _full(values):
    return [values[c] for c in LAYERS[:6]]+[values['Sqqg']+values['Sggg']]

def calculate(N=186,dps=68,verbose=False):
    with ctx.workdps(dps):
        start = perf_counter()
        sources = source_rows()
        initial = anchor(sources,N)
        if verbose:
            print('anchor sec',round(perf_counter()-start,2),flush=True)
        answer = {}
        for side in (0,1):
            p,b = numerator(sources,side,N,initial,verbose)
            moments = {name:_integrals(p,b,side,name,N) for name in WEIGHTS}
            points = {key:_pointcheck(p,b,side,arb(key),N) for key in ('0.5','1')}
            answer[side] = dict(moments=moments,points=points)
            if verbose:
                print('point',side,[str(x) for x in _full(points['0.5'])],flush=True)
        for name in WEIGHTS:
            v = {c:sum(answer[s]['moments'][name][0][c] for s in (0,1)) for c in LAYERS}
            answer[name] = v
            if verbose:
                print(name,[str(x) for x in _full(v)],flush=True)
        if verbose:
            print('total seconds',round(perf_counter()-start,2),flush=True)
        return answer


def as_table(a,N,dps):
    def values(data):
        return dict(vector=[v.str(dps) for v in _full(data)],
                    split={k:q.str(dps) for k,q in data.items()},
                    midpoints=[v.mid().str(dps,radius=False) for v in _full(data)],
                    max_radius=max(v.rad() for v in _full(data)).str(10))
    table = dict(N=N,dps=dps,columns=vv.COLORS,
                 conventions='UV renormalized, bare IR, b^0 first, open angle, no contacts, M0 z^lambda (1-z), M1 z (1-z)^lambda, C 6 z(1-z)',
                 moments={name:values(a[name]) for name in WEIGHTS},endpoints={})
    for side in range(2):
        loc = dict(values={key:values(data) for key,data in a[side]['points'].items()},weights={})
        table['endpoints'][side] = loc
        for name in WEIGHTS:
            half,shift,pp = a[side]['moments'][name]
            leading = {col:[q[-1].str(dps) for q in terms] for col,terms in pp.items()}
            regulated = (name=='M0' and not side) or (name=='M1' and side)
            vanishing = [v for c in LAYERS for q in pp[c] for v in (q[:-1] if regulated and c not in ('Sqqg','Sggg') else q)]
            loc['weights'][name] = dict(half=values(half),regulator_shift=values(shift),
                                       coefficient_t_minus_1_log_k=leading,
                                       apparent_power_poles_contain_zero=all(v.contains(0) for v in vanishing),
                                       max_apparent_power_pole=max(v.abs_upper() for v in vanishing).str(8))
    return table

def moments(N=236,dps=74,verbose=False):
    """Return order M0,M1,C as 3 x 7 Arb balls."""
    data = calculate(N,dps,verbose)
    with ctx.workdps(dps):
        return [_full(data[name]) for name in WEIGHTS]

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--order',type=int,default=236)
    parser.add_argument('--dps',type=int,default=74)
    parser.add_argument('--save',action='store_true')
    options = parser.parse_args()
    with ctx.workdps(options.dps):
        data = calculate(options.order,options.dps,True)
        table = as_table(data,options.order,options.dps)
    if options.save:
        (vv.ROOT/'results'/'v20vv_moments.json').write_text(json.dumps(table,indent=2)+'\n',encoding='utf-8')

