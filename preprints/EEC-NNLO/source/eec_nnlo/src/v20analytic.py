"""A no-quadrature definition of the physical open NNLO EEC and contacts.

The outer sums are finite but very large. This module exposes the summands,
the exact Laurent jets and per-block error budgets. It never treats as zero
any families not included in a partial evaluation. See v20analytic.md.
"""
from v20horn import iterblocks,Block,ctx,arb,Q,tail,truncated,rational
from v20kernel import colors,results
from v20fast import values,target_degree
from v20a3 import stream3,residue
from dataclasses import dataclass
from math import prod
import json

Z3=((0,0,0),(11,0,0),(0,11,0),(-4,0,0),(0,-4,11),(0,0,-4),(0,0,0))
nf5=(Q(64,27),Q(16,3),Q(12),Q(40,9),Q(10),Q(25,3),Q(40,99))
families=dict(UV=39,RR=630,RV=1016)

def colour(label):return colors.index(label)
def weights(label):
    if label=='nf5':return nf5
    return tuple(Q(int(k==colour(label)))for k in range(7))
def UV_weights(label):
    return tuple(sum(x*v[i]for x,v in zip(weights(label),Z3))/3 for i in range(3))
def verify_coverage():
    D={}
    for mode in ['point','mellin']:
        for cut,expected in families.items():
            c=json.loads((results/f'v20cones_{mode}_{cut}.json').read_text(encoding='utf8'))
            assert c['families']==expected==len(c['rows'])
            assert sum(u[3]for u in c['rows'])==c['simplices']
            if mode=='mellin':
                assert c['max_same_slope'].get('3',0)<=1
            D[mode,cut]=[c['rays'],c['maximal'],c['simplices']]
    return D

@dataclass
class Summand:
    key:tuple
    multiplier:Q
    order:int
    block:Block
    face:bool=False
    def truncated(self,N,absolute_atoms=False):
        """Exact rational jet and enclosure of its transcendental factor only."""
        ctx.cap=max(ctx.cap,self.block.poles+self.order+1)
        if self.face:x=residue(self.block,N,self.order,absolute_atoms)
        else:x=truncated(self.block,N,self.order,absolute_atoms)[self.order]
        return x*arb(self.multiplier)
    def remainder(self,N):
        """Absolute error excluding all rounding and other terms."""
        return abs(arb(self.multiplier))*tail(self.block,N,self.order)
    def enclose(self,N):
        return self.truncated(N)+arb(0,self.remainder(N))
    def degree(self,absolute_error):
        return target_degree(self.block,arb(absolute_error)/abs(arb(self.multiplier)),self.order,False)

def point_terms(z,label,*,cuts=('RR','RV','UV'),indices=None,cones=None,rows=None):
    """Summands AFTER taking the physical b powers. Add vv_open exactly once.
    Indices within a family are zero based; rows follow f.expanded(col=None).
    """
    z=rational(z)
    for name in cuts:
        W=UV_weights(label)if name=='UV'else weights(label)
        degree=int(name=='UV')
        if not any(W):continue
        for i in (range(families[name]) if indices is None else indices):
            for j,k,B in iterblocks(name,i,z,cone_ids=cones,term_ids=rows):
                if W[B.color]:
                    yield Summand((name,i,j,k),W[B.color],degree,B)

def vv_open(z,label,digits=18):
    """Ordinary three-body UV-renormalized double virtual, before IR matching."""
    from v20vv import enclose
    V=enclose(z,digits)
    with ctx.workdps(max(ctx.dps,digits+24)):
        return sum(arb(a)*u for a,u in zip(weights(label),V[4]))

# Both contacts are fixed by the jet calculation.  The alternative
# Mellin route is retained for independent checks, never added twice.
forward_unresolved=frozenset()

def forward_value(c):
    """Exact coefficient of delta(z), stripped of the Born color monomial."""
    from v20closed import coefficient
    return coefficient(c,'v0')

def forward_offset(label):
    """Complete forward contact in the Born scheme at mu=Q."""
    return forward_value(label)

def forward_terms(label,*,cuts=('RR','RV'),indices=None,cones=None,rows=None):
    """All colors are closed. No supplementary sums are needed."""
    weights(label)
    return iter(())

def raw_forward_terms(label,*,cuts=('RR','RV'),indices=None,cones=None,rows=None):
    """Independent reconstruction of -X/48 in the five originally open channels.
    Add it only to the corresponding V0_before_X.  Fff and S are not included.
    """
    W=weights(label)
    if not any(W[:5]):return
    for name in cuts:
        if name not in ('RR','RV'):raise ValueError('RR and RV only')
        for i in (range(families[name]) if indices is None else indices):
            for j,k,l,B in stream3(name,i,sector_ids=cones,term_ids=rows):
                if B.color<5 and W[B.color]:
                    yield Summand((name,i,j,k,l),W[B.color]/3,1,B,True)

def error_budget(stream,absolute_error):
    """If all emitted degrees are used, the total omitted tail is < absolute_error.
    The factor 1/[i(i+1)] does not need the size of the product sum in advance.
    """
    for i,q in enumerate(stream,1):
        yield q,q.degree(arb(absolute_error)/i/(i+1))

def evaluate_stream(stream,N):
    """All selected summands, degree N for each one; includes tail enclosures.
    The returned number only describes the supplied stream. Opening a full stream
    enumerates millions of cones before any source or positive-atom expansion.
    """
    s=arb(0)
    for t in stream:s+=t.enclose(N)
    return s
