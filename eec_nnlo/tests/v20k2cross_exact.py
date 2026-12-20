"""Exact coefficient comparisons between v9 splitting tensors and v20 K2."""
import json
from collections import defaultdict
from math import prod
from itertools import permutations
from functools import lru_cache
import sympy as sp
from flint import fmpq_mpoly_ctx as Ctx, fmpq as Q
import v20k2cross as direct
import v20kq as quark
import v20kg as gluon
from v20endface_nonab import kernels,t,r,e

C = Ctx.get(('a','l','m','x','y','b'))
a,l,m,x,y,b = C.gens()
S = a+l+m
r0 = 1-x-y
xyz = x,y,r0
E = {(0,1):a,(0,2):l,(1,2):m}
def permute(p,perm):
    edges = [E[tuple(sorted((perm[i],perm[j])))] for i,j in E]
    return p.compose(*edges,xyz[perm[0]],xyz[perm[1]],b)

def add(u,w):
    p,q=u
    f,g=w
    t=q.gcd(g)
    a,b=g/t,q/t
    p = p*a+f*b
    q = q*a
    t=p.gcd(q)
    return p/t,q/t

def fraction(table,generators):
    d = [max(0,-min(e[i] for e in table)) for i in range(len(generators))]
    def term(e):
        return prod((x**k for x,k in zip(generators,e) if k),start=generators[0].context().constant(1))
    p = sum((value*term(tuple(k+h for k,h in zip(e,d))) for e,value in table.items()))
    q = term(d)
    g = p.gcd(q)
    return p/g,q/g

def raw_tensors():
    raw = json.loads((direct.ROOT/'results/v9factor.json').read_text(encoding='utf-8'))
    o = C.constant(0)
    table = []
    for col,src in zip(direct.COLS,direct.SOURCES):
        p,d = [direct.read(z).compose(o,o,a,l,m,x,y,o,o,o,-b) for z in raw[src][col[0].upper()]]
        for perm in ((1,0,2),(0,2,1)):
            assert p*permute(d,perm)==d*permute(p,perm)
        table.append((p,d))
    return table

def jet4(table):
    """Restore the arbitrariness of the measured invariant a by homogeneity."""
    groups = [defaultdict(lambda:C.constant(0)) for c in range(3)]
    for (c,(i,j,k,D,F,n,X,Y,R)),q in quark.split_records().items():
        power = i+2+F-n,j+2+D-n,k-D-F,-X,-Y,-R,n-2-D-F,D,F,-n
        groups[c][power] += sum(w*b**u for u,w in enumerate(q.coeffs()))
    for row,(p,d) in zip(groups,table):
        num,den = fraction(row,(x,y,r0,1-x,1-y,x+y,a,l,m,S))
        u,w = add((num,den),tuple(permute(t,(1,0,2)) for t in (num,den)))
        assert u*d==12*(1+b)*p*w

def fpoly(expr,A,B,H):
    num,den = sp.fraction(sp.cancel(expr))
    def one(q):
        return C.from_dict({(0,0,0,*h):Q(str(w)) for h,w in sp.Poly(q,A,B,H,domain=sp.QQ).terms()})
    return one(num),one(den)

def gluon_sym(table):
    """Undo the folded detector average and compare before transverse projection."""
    A,B,H = sp.symbols('A B H')
    T,V = 1-A-B,A/(A+B)
    o = C.constant(1)
    for i,name in enumerate(('AA','Af','Ff')):
        if name=='Ff':
            f = -3+H+(1-T)*(-2+4/(1+H))
            g = 2*(1+T**2-(T+2*A*B)/(1+H))
            K,c = 0,b-1
        else:
            f,g = [v.subs({e:-H,t:T,r:V},simultaneous=True) for v in kernels(name)[:2]]
            K,c = (-(1+b)/2,(1+b)*(1-b)/2) if name=='AA' else (1,0)
        f0,f1 = fpoly(f,A,B,H)
        g0,g1 = fpoly(g,A,B,H)
        single = add((f0,f1*a*S),(g0,g1*l*m))
        qq,dq = table[2]
        u,w = add((K*qq,dq),(c*o,S**2))
        for perm in permutations(range(3)):
            num,den = (permute(obj,perm) for obj in single)
            u,w = add((u,w),(num,6*den))
        p,d = table[3+i]
        assert u*d==p*w,name

def post_angle():
    """Compare all 18 rational coefficients before either energy integration."""
    R,X,Y,h = direct.R,direct.x,direct.y,direct.b
    V = X,Y,1-X-Y,1-X,1-Y,X+Y
    items = [[defaultdict(lambda:R.constant(0)) for k in range(3)] for i in range(6)]
    for (c,j,p),q in quark.angular().items():
        v = sum(a*h**k for k,a in enumerate(q.coeffs()))
        items[c][j][p] += v
        if c==2:
            items[3][j][p] -= (1+h)*v/2
            items[4][j][p] += v
    for (c,j,p),q in gluon.nonabelian().items():
        items[(4,3,5)[c]][j][p] += sum(a*h**k for k,a in enumerate(q.coeffs()))
    for col,row,new in zip(direct.COLS,items,direct.rows(),strict=True):
        for k,(t,(p,d)) in enumerate(zip(row,new)):
            if not t:
                assert not p
                continue
            f,g = fraction(t,V)
            n,m = 6*(1+h)**2*p*g-d*f,d*g
            if k==2:
                assert not n,(col,k)
            else:
                assert n*m.compose(Y,X,h)+n.compose(Y,X,h)*m==0,(col,k)
    return True

def edge():
    """Independent beta/harmonic sum for [b^5] b J. No Fuchs transport."""
    from moments_v0 import at_one
    # products of strict H_(n-1)^(j) by merging tied largest indices.
    @lru_cache(None)
    def merge(k,seq):
        ans = []
        for i in range(len(seq)+1):
            ans.append(seq[:i]+(k,)+seq[i:])
            if i<len(seq):
                ans.append(seq[:i]+(k+seq[i],)+seq[i+1:])
        return ans
    def mzv(t):
        w = sum(((0,)*(j-1)+(1,) for j in t),())
        return (-1)**len(t)*at_one(w)
    a,H1,H2,H3 = sp.symbols('a H1 H2 H3')
    p = -2*a-3*(H1+a)
    q = a*a+sp.Rational(7,2)*(H2+a*a)
    w = -sp.Rational(2,3)*a**3-9*(H3+a**3)
    out = [sp.S.One,sp.S.Zero]
    for poly in (1,p,q+p*p/2,w+p*q+p**3/6):
        v = 0
        for (j,k,l,m),weight in sp.Poly(poly,a,H1,H2,H3).terms():
            seqs = [()]
            for z in (1,)*k+(2,)*l+(3,)*m:
                seqs = [s for seq in seqs for s in merge(z,seq)]
            v += weight*sum(mzv((2+j,)+seq) for seq in seqs)
        out.append(sp.expand(v))
    def gamma_pair(a,d):
        v = [sp.S.One]
        for k in range(1,6):
            v.append(sp.expand(sum(v[k-i]*((-a)**i+(-d)**i-(-a-d)**i)*sp.zeta(i) for i in range(2,k+1))/sp.Integer(k)))
        return v
    beta = gamma_pair(1,2)
    full = [sp.expand(sum(out[k-i]*beta[i] for i in range(k+1))) for k in range(6)]
    U,V = gamma_pair(2,2),gamma_pair(1,3)
    # Independent MZV constants for regular 0/1 words only.
    got = quark.boundary(at_one,5)
    for i in range(6):
        vec = sp.Matrix([U[i]/2,V[i],full[i],-U[i]/2,-V[i]/3,-2*V[i]/3]+[0]*6)
        assert (vec-got[i]).applyfunc(sp.expand)==sp.zeros(12,1)
    M0,M1,M2 = quark.second_conn()
    assert M0.is_diagonalizable() and M1.is_diagonalizable()
    assert M0.eigenvals()=={2:5,3:2,4:5}
    assert M1.eigenvals()=={0:6,2:3,4:3}
    return dict(bJ=list(map(str,full)),boundary='exact through b^5',eigen0='2^5,3^2,4^5',eigen1='0^6,2^3,4^3')

if __name__=='__main__':
    ns = raw_tensors()
    print('all six v9 tensors symmetric',flush=True)
    jet4(ns)
    print('all q tensors',flush=True)
    gluon_sym(ns)
    print('all g tensors',flush=True)
    post_angle()
    print('18 rows',flush=True)
    data = dict(source='results/v9factor.json, e=-b',full_permutation_symmetry=True,
                pre_angular_identity=list(direct.COLS),post_angular_rational_identities=18,Fuchs=edge())
    print(data)
    (direct.ROOT/'results/v20k2cross_exact.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
