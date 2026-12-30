"""A second, exact Dalitz integration of the C moment, independent of the angle reduction."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import json
import time

from flint import fmpq,fmpq_mpoly_ctx
import sympy as sp
from moments_gpl import shuffle
import v20hard as hard
import v20hard_build as build

CTX = fmpq_mpoly_ctx.get('y z w iy iz iw ay az aw ly lz lw dy dz dw p u'.split())
y,z,w,iy,iz,iw,ay,az,aw,ly,lz,lw,dy,dz,dw,p,u = CTX.gens()
tree = y*iz+z*iy+2*w*iy*iz

def antenna():
    """Independent finite one-loop antenna. dy,dz = Li2(1-s)-zeta2; dw = Li2(1-w)."""
    Ryz = ly*lz+dy+dz+p/6
    Rwy,Rwz = lw*ly+dw+dy,lw*lz+dw+dz
    left = (-4+7*p/6-Ryz-(ly**2+lz**2)/2)*tree+1
    right = (-4+7*p/12-Rwy-Rwz-lw**2/2)*tree+2*w*aw+2*lw*(2*w*aw+w**2*aw**2)
    for a,b,ia,ib,oa,ob,h,R in ((y,z,iy,iz,ay,az,ly,Rwy),(z,y,iz,iy,az,ay,lz,Rwz)):
        left += (w+b)*ia/2-a*ob/2+h*(2-a*b*oa**2/2+2*(a-b)*oa)
        right += -(w+b)*ia/2+w*ob/2+h/2*(w*a*oa**2+(4*w+a)*oa)+R*(2*w+a)*ib
    return 2*right,left-right

def operators():
    rows = build.entries()['sum_no_catani'][-1]
    factors = (tree,*antenna())
    result = {}
    for col,row in zip(hard.COLORS,rows):
        acc = CTX.constant(0)
        for e,c in row.terms():
            v = factors[e[6]+2*e[7]]*fmpq(int(c.p),int(c.q))
            for n,x in zip(e,(ly,lz,lw,p/6,u,p**2/90)):
                if n:
                    v *= x**n
            acc += v
        result[col] = acc
    return result

# List of (Z-word,Y-word,coefficient). Here all words are Goncharov G;
# the Y letters 2 and 3 mean 1-Z and -Z, respectively.
HG = ((((),(0,),1),),(((0,),(),1),),(((1,),(),1),((),(2,),1)),
      (((),(1,0),-1),),(((1,0),(),-1),),
      (((0,1),(),-1),((1,),(3,),-1),((),(3,2),-1)))

@lru_cache(None)
def word_product(powers):
    ans = {((),()):1}
    for n,fac in zip(powers,HG,strict=True):
        for _ in range(n):
            out = defaultdict(int)
            for (h,g),q in ans.items():
                for a,b,c in fac:
                    for r,i in shuffle(a,h).items():
                        for t,j in shuffle(b,g).items():
                            out[r,t] += q*c*i*j
            ans = out
    return ans

def records(poly):
    """The existing Dalitz projector adds both orderings at -1/8 each."""
    rows = defaultdict(Q)
    for e,c in poly.terms():
        e = tuple(map(int,e))
        powers = tuple(e[j]-e[j+3] for j in range(3))+tuple(-a for a in e[6:9])
        for hg,v in word_product(e[9:15]).items():
            rows[powers,hg,e[15],e[16]] -= 4*Q(int(c.p),int(c.q))*v
    return [(e,hg,c,k,l) for (e,hg,k,l),c in rows.items() if c]

def integrator():
    """Bind isolated copies to the alternate antenna, leaving the original caches intact."""
    g = hard._private('amplitude_qqg')
    m = hard._private('amplitude_qqg_moments')
    ops = {ch:records(poly) for ch,poly in operators().items()}
    original = g.terms_for
    def provider(ch):
        return ops[ch] if ch in ops else original(ch)
    g.terms_for = m.terms_for = provider
    m.reduction = g.reduction
    for ch in ops:
        assert all(k!=6 for k,i,j,q in g.reduction(ch)[2])
    return m

def read(name):
    return json.loads((hard.ROOT/'results'/(name+'.json')).read_text(encoding='utf-8'))

def make():
    start = time.perf_counter()
    m = integrator()
    antenna_prior = read('amplitude_qqg_ns_weight')
    corrected = {}
    for label in 'ABCDEF':
        # In the comparison path only, subtract R exactly from the earlier
        # integral of 20+11+R before forming the six Catani components.
        R = m.outer(m.calc('zz',label+'R'))
        corrected[label] = sp.sympify(antenna_prior[label]['expression'])-R
        print('Catani',label,time.perf_counter()-start,flush=True)
    A,B,C,D,E,F = (corrected[ch] for ch in 'ABCDEF')
    catani = [8*C,-4*B-8*C,2*(A+B+C),-8*E,4*(D+E),8*F]
    vector = {}
    for col,rem in zip(hard.COLORS[:6],catani,strict=True):
        op = m.outer(m.calc('zz',col))
        vector[col] = sp.expand(6*(op+rem))
        print('matched',col,time.perf_counter()-start,flush=True)
    qs = sp.sympify(read('amplitude_qqg_contact')['zz']['expression'])
    gs = sp.sympify(read('moments_ggg_z1mz')['exact'])
    vector['S'] = sp.expand(6*(qs+gs))
    # Evaluate the common GPL basis once, then form all seven combinations.
    # G(2,1;1) = -int_0^1 log(x)/(1+x) dx = zeta(2)/2.
    vector = {k:sp.expand(v.subs(sp.Symbol('G21'),sp.pi**2/12)) for k,v in vector.items()}
    symbols = sorted(set().union(*(expr.free_symbols for expr in vector.values())),key=str)
    assert all(str(v)[0]=='G' and set(str(v)[1:])<=set('012') for v in symbols)
    # For all 0,1,2 words, a path split at 1/2 avoids endpoint divergences.
    # Reuse the simultaneous high-precision GPL series from moments_ggg_weight.
    values = dict(zip(vector,m.numerical(sp.Matrix(list(vector.values())),dps=48),strict=True))
    target = (sp.Rational(680,81)-8*sp.pi**2/27)*(4*sp.pi**2-33)
    assert sp.expand(vector['Fff']-target)==0
    diff = sp.N(values['Fff']-target,30)
    assert abs(diff)<sp.Rational(1,10**28),diff
    return dict(columns=hard.COLORS,weight='6 z(1-z), Born dz, a^3 matched 3-body',
                notation='Gabc = G(a,b,c;1), kernels dt/(t-a), letters 0,1,2',
                symbols=len(symbols),max_word_length=max(len(str(v))-1 for v in symbols),
                expression={k:str(v) for k,v in vector.items()},decimal={k:str(v) for k,v in values.items()},
                simple_Fff=str(target),simple_Fff_gap=str(diff))

if __name__=='__main__':
    report = make()
    path = hard.ROOT/'results/v20hard_c.json'
    path.write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(report['decimal'])
