"""Exact D-layer identity in all ten unconstrained pair invariants."""
import hashlib
import json
import re
from collections import Counter, defaultdict
from math import prod
from flint import fmpq as F, fmpq_poly as Poly
from pathlib import Path

from amplitude_antenna import read_member
import cdrq5 as q

ROOT = Path(__file__).resolve().parents[1]
TREE_HASH = '6565207bb1591bf0067d130a8102a2d116e0dbe749ff99fa5b4394c123015b0c'
ORDERS = ('12345', '12435', '21345', '21435')

def statements(source, name):
    body = re.search(r'^      (?:real\(8\) )?function '+name+r'\(.*?^      end\s*$', source, re.S|re.M)[0]
    out = []
    for line in body.splitlines():
        if not line.strip() or line[0]!=' ':
            continue
        assert not line[72:].strip()
        chunk = line[6:72].replace(' ', '')
        if line[5]==' ':
            out.append(chunk)
        else:
            out[-1] += chunk
    return out

def mask(s):
    return sum(1 << (int(c)-1) for c in s)

def primitive(source,name,order):
    lines = statements(source, name)
    assert lines[-3:]==[name+'=wt/y34**2','return','end']
    subs = {str(i): t for i,t in enumerate(order,1)}
    def perm(v):
        return mask(''.join(subs[c] for c in v))
    y = {'y'+str(a+1)+str(b+1):q.mass(perm(str(a+1)+str(b+1))) for a,b in q.PAIRS}
    for line in lines[2:lines.index('wt=0d0')]:
        lhs,rhs = line.split('=')
        assert q.mass(perm(lhs[1:]))==sum(y[v] for v in rhs.split('+'))
    for line in lines[lines.index('wt=0d0')+1:-3]:
        assert line.startswith('wt=wt+'), line[:80]
        denominator=[perm('34')]*2
        def repl(match):
            denominator.extend([perm(match[1])]*int(match[2]))
            return "1"
        pol = re.sub(r'y(\d+)\*\*\(-(\d+)\)',repl,line[6:])
        assert re.fullmatch(r'[0-9y*()+\-]+',pol),pol[:80]
        assert set(re.findall(r'y\d+',pol))<=set(y)
        w=eval(pol,{'__builtins__':{}},y) + q.new()
        assert w.total_degree()==len(denominator)-2
        yield tuple(sorted(denominator)),w


def antenna_leading():
    """Read the E40i numerator separately to verify EA has no double-soft residue."""
    import sympy as sp
    t=sp.Symbol('t',positive=True)
    raw=read_member('src/core/ants.f')
    assert hashlib.sha256(raw).hexdigest()=='fbfc353ece02bda146c3a84823b645d66170955000c093da0d3790ef282ad5bc'
    env=dict(s13=3*t/4,s14=3*t/4,s34=4*t**2,s35=t/2,s45=t/2,s15=sp.Rational(1,4))
    rows=statements(raw.decode(),'E40i')
    for row in rows[rows.index('s134=s13+s14+s34'):-2]:
        key,expr=row.split('=')
        expr=expr.replace('0d0','0')
        assert key in ('s134','s345','s1345','wt','E40i')
        assert re.fullmatch(r'[0-9swt()+*/\\-]+',expr)
        env[key]=eval(expr,{'__builtins__':{}},env)
    coeff=sp.cancel(t**4*env['E40i']).subs(t,0)
    return F(str(coeff))

def soft_proof():
    """Symmetric double-soft ray. Rational CDR and antenna Laurent coefficients."""
    t=Poly([0,1])
    a=F(1,2)
    b=F(1,4)
    x,y,z=3*t/4,t/2,4*t**2
    # Momentarily omit the common CM scaling 1/(1+2t)^2, irrelevant at leading order.
    S=(a,x,x,b,x,x,b,z,y,y)
    def mass(m):
        return sum(v for v,(i,j) in zip(S,q.PAIRS) if (m>>i)&(m>>j)&1)
    def lead(p):
        k=next(k for k,c in enumerate(p) if c)
        return k,p[k]
    def T(u,v,w):
        return v/w+w/v+2*u/(v*w)
    nums=defaultdict(lambda:Poly())
    powers={}
    for d,p,l,w in q.blocks():
        for e,c in w.to_dict().items():
            if e not in powers:
                powers[e]=prod(s**int(k) for k,s in zip(e,S))
            nums[d]+=(l+1)*4**p*c*powers[e]
    common=Counter()
    for d in nums:
        common|=Counter(d)
    bottom=prod(mass(m) for m in common.elements())
    top=sum(p*prod(mass(m) for m in (common-Counter(d)).elements()) for d,p in nums.items())
    kn,n=lead(top)
    kd,d=lead(bottom)
    assert kn-kd==-4
    hard=n/(128*8*d)
    # Leading B40i(1,3,4,5) numerator, common t^2 stripped in each summand.
    w=(2*b**2*z[2]-4*b*x[1]*y[1])/(4*x[1]*y[1])+b/2+b/2
    eg=w/(z[2]**2*b)
    wt=a*(1-a/(a+b)**2)+2*b*(1-b/(2*b*(a+b)))
    proper=eg*T(a,b,b)/4
    swapped=eg*T(b,b,a)/4
    assert antenna_leading()==eg
    assert hard==proper==F(3,8) and wt==F(2,9)
    assert (1-swapped/hard)==F(23,36)
    return dict(bare_D=str(hard), E40G=str(eg), E40i=str(eg), moment=str(wt),weighted_D=str(hard*wt),
                original_residue=str((hard-swapped)*wt), original_ratio=str(1-swapped/hard))

def proof():
    raw = read_member('src/Zqq/treeZQ.f')
    assert hashlib.sha256(raw).hexdigest()==TREE_HASH
    source = raw.decode()
    merged = defaultdict(q.new)
    out = {'tree_sha256':TREE_HASH, 'cdr_blocks':len(q.blocks()),'orders':ORDERS}
    for d,p,l,w in q.blocks():
        merged[tuple(sorted(d))] += (l+1)*4**p*w
    for name in ['A14352','A15432']:
        for order in ORDERS:
            terms = list(primitive(source,name,order))
            out[name+'_terms']=len(terms)
            for d,w in terms:
                merged[d] -= 8*w
    common=Counter()
    for d,w in merged.items():
        if w:common |= Counter(d)
    out['common_denominator']={''.join(str(i+1) for i in range(5) if m>>i&1):n for m,n in common.items()}
    out['common_degree']=sum(common.values())
    out['merged_denominators']=sum(bool(w) for w in merged.values())
    out['max_partial_support']=0
    residual=q.new()
    for d,w in sorted(merged.items()):
        if not w:continue
        residual+=w*prod(q.mass(m) for m in (common-Counter(d)).elements())
        out['max_partial_support']=max(out['max_partial_support'],len(residual))
    out['residual_monomials']=len(residual)
    assert not residual, out
    out["double_soft_t4"]=soft_proof()
    return out

if __name__=='__main__':
    obj=proof()
    print(json.dumps(obj,indent=2))
    (ROOT/'results/v5ad.json').write_text(json.dumps(obj,indent=2)+'\n')
