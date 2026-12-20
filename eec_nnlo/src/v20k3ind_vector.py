"""Independent full-color check via the renormalized V -> q qbar g helicities.

Read Gehrmann et al. 2306.10170. For z=s23/Q^2 -> 0 use [log z]
to eliminate the unknown hard function, retaining all colors.
All arithmetic, including the dependence on y=s13/Q^2, is exact.
"""
from __future__ import annotations
from collections import Counter, defaultdict
from functools import lru_cache
import json
from math import comb
import re

from flint import fmpq as Q, fmpq_poly as Poly
from v20k3ind_source import ROOT, source


@lru_cache(None)
def shuffle(u,v):
    if not u or not v:
        return {u + v: 1}
    out = Counter()
    for a,b in ((u,v),(v,u)):
        for w,n in shuffle(a[1:],b).items():
            out[(a[0],)+w] += n
    return dict(out)


# A term has coefficient Q and monomial
# z^j y^r (1-y)^s i^m pi^p zeta3^a zeta5^b G_w(y) log^u(z) Nc^v Nf^h.
# Bound d counts factors 1/z before cancellations. We keep j <= 1-d
# at every stage. Final d=2 (alpha_i,gamma3), d=3 (gamma1,2).
class Jet(dict):
    def __init__(self, terms=(), d=0):
        super().__init__(terms)
        self.d = d

    def plus(self, other, sign=1):
        d = max(self.d, other.d)
        out = Jet(((k,c) for k,c in self.items() if k[0]<=1-d),d)
        for k,c in other.items():
            if k[0] > 1-d:
                continue
            q = out.get(k,0) + sign*c
            if q:
                out[k] = q
            else:
                out.pop(k,None)
        return out

    def times(self, other):
        d = self.d + other.d
        out = Jet((),d)
        for (j,r,s,m,p,a,b,w,U,V,F),c in self.items():
            for (h,u,v,n,l,x,y,t,R,S,G),q in other.items():
                if j+h > 1-d or U+R>1:
                    continue
                coef = -c*q if m and n else c*q
                for W,num in shuffle(w,t).items():
                    k = j+h,r+u,s+v,m^n,p+l,a+x,b+y,W,U+R,V+S,F+G
                    val = out.get(k,0) + num*coef
                    if val:
                        out[k] = val
                    else:
                        out.pop(k,None)
        return out


def mono(c=1, j=0, r=0, s=0, m=0, p=0, a=0, b=0, w=(), log=0, nc=0, nf=0):
    d = max(0,-j)
    return Jet({(j,r,s,m,p,a,b,w,log,nc,nf): Q(c)} if c and j<=1 else (), d)


@lru_cache(None)
def variable(tok):
    if tok.isdigit():
        return mono(int(tok))
    if tok == 'Nc':
        return mono(nc=1)
    if tok == 'Nf':
        return mono(nf=1)
    if tok == 'Pi':
        return mono(p=1)
    if tok == 'I':
        return mono(m=1)
    if tok == 'y':
        return mono(r=1)
    if tok == 'z':
        return mono(j=1)
    if tok == 'Zeta[3]':
        return mono(a=1)
    if tok == 'Zeta[5]':
        return mono(b=1)
    if tok.startswith('G['):
        *word,arg = tok[2:-1].split(',')
        if arg == 'y':
            assert set(word)<={'0','1'}
            return mono(w=tuple(map(int,word)))
        assert arg=='z' and set(word)<={'0','1','-y','1-y'}
        # [log^0 z] G(0^u,c,0^v;z)=(-1)^(v+1)*binomial(u+v,v)*z/c+O(z^2).
        nz = [i for i,k in enumerate(word) if k!='0']
        if not nz:
            return mono(log=1) if len(word)==1 else mono(0)
        if len(nz)!=1:
            return mono(0)
        u = nz[0]
        v = len(word)-1-u
        c = (-1)**(v+1)*comb(u+v,v)
        # A single log survives as an independent Laurent coefficient.
        d = (-1)**v*comb(u+v-1,v-1) if v else 0
        inv = {'1':mono(),'-y':mono(-1,r=-1),'1-y':mono(s=-1)}[word[u]]
        return inv.times(mono(c,j=1).plus(mono(d,j=1,log=1)))
    raise ValueError(tok)


@lru_cache(None)
def denominator(name):
    # Only products of the listed affine factors occur in the denominator.
    # A first-order expansion at z=0 suffices before multiplication by z^-d.
    cases = {
        'Nc': mono(nc=-1), 'y': mono(r=-1), 'z': mono(j=-1),
        '-1+y': mono(-1,s=-1), '-1+z':mono(-1).plus(mono(-1,j=1)),
        'y+z': mono(r=-1).plus(mono(-1,j=1,r=-2)),
        '-1+y+z':mono(-1,s=-1).plus(mono(-1,j=1,s=-2))}
    out = mono()
    for t in name.split('*'):
        x,sep,n = t.partition('^')
        if x.startswith('(') and x.endswith(')'):
            x = x[1:-1]
        base = mono(Q(1,int(x))) if x.isdigit() else cases[x]
        for _ in range(int(n) if sep else 1):
            out = out.times(base)
    return out


@lru_cache(None)
def expansion(name,loop):
    # Expressions are parsed, never executed. The exact spelling of each
    # file, including these boundaries between epsilon orders, is hashed.
    raw = re.sub(r'\s+','',source(name).decode('ascii'))
    ns = raw.split(str(loop)+',"NS"]->',1)[1].split(','+name[:-1]+'[',1)[0]
    top = 6-2*loop
    starts = [0]
    depth = 0
    for i,c in enumerate(ns):
        depth += (c=='(')-(c==')')
        if i and depth==0 and c in '+-':
            starts.append(i)
    assert depth==0
    starts.append(len(ns))
    result = defaultdict(list)
    for a,b in zip(starts,starts[1:]):
        t = ns[a:b]
        p = 0
        m = re.search(r'/eps(?:\^(\d+))?$', t)
        if m:
            p = -int(m[1] or 1)
            t = t[:m.start()]
        m = re.match(r'([+-]?)eps(?:\^(\d+))?\*', t)
        if m:
            assert p==0
            p = int(m[2] or 1)
            t = m[1]+t[m.end():]
        assert 'eps' not in t and -2*loop<=p<=top
        result[p].append(t)
    return {p:''.join(v).removeprefix('+') for p,v in result.items()}


def parse(t):
    for v in ('y','z','(-1+y+z)'):
        t = t.replace(v+'^(-1)','(1/'+v+')')
    tokens = re.findall(r'G\[[^\[\]]+\]|Zeta\[\d+\]|Pi|Nc|Nf|[yzI]|[0-9]+|[+\-*/()^]',t)
    assert ''.join(tokens)==t
    tokens.append('!')
    i = 0

    def primary():
        nonlocal i
        ch = tokens[i]
        i += 1
        if ch=='-':
            return mono(-1).times(primary())
        if ch=='(':
            val = expr()
            assert tokens[i]==')', tokens[i-10:i+7]
            i += 1
        else:
            val = variable(ch)
        if tokens[i]=='^':
            n = int(tokens[i+1])
            i += 2
            assert 1<=n<=16
            base = val
            for _ in range(n-1):
                val = val.times(base)
        return val

    def mul():
        nonlocal i
        ret = primary()
        while tokens[i] in ('*','/'):
            op = tokens[i]
            i += 1
            if op=='*':
                ret = ret.times(primary())
            else:
                first = i
                if tokens[i]=='(':
                    i += 1
                    depth = 1
                    while depth:
                        depth += (tokens[i]=='(')-(tokens[i]==')')
                        i += 1
                    key = ''.join(tokens[first+1:i-1])
                else:
                    i += 3 if tokens[i+1]=='^' else 1
                    key = ''.join(tokens[first:i])
                if tokens[i]=='^':
                    key='('+key+')^'+tokens[i+1]
                    i += 2
                ret = ret.times(denominator(key))
        return ret

    def expr():
        nonlocal i
        val = mul()
        while tokens[i] in ('+','-'):
            sign = 1 if tokens[i]=='+' else -1
            i += 1
            val = val.plus(mul(),sign)
        return val

    out = expr()
    assert tokens[i]=='!'
    return out


@lru_cache(None)
def at_one(w):
    # Binary GPLs through weight five. Tangential value at x=1.
    base = {():mono(), (0,1):mono(Q(-1,6),p=2),
            (0,0,1):mono(-1,a=1), (0,1,1):mono(a=1),
            (0,0,0,1):mono(Q(-1,90),p=4), (0,0,1,1):mono(Q(1,360),p=4),
            (0,1,0,1):mono(Q(1,120),p=4), (0,1,1,1):mono(Q(-1,90),p=4),
            (0,0,0,0,1):mono(-1,b=1),
            (0,0,0,1,1):mono(2,b=1).plus(mono(Q(-1,6),p=2,a=1)),
            (0,0,1,0,1):mono(Q(-11,2),b=1).plus(mono(Q(1,2),p=2,a=1)),
            (0,1,0,0,1):mono(Q(9,2),b=1).plus(mono(Q(-1,3),p=2,a=1))}
    if w in base:
        return base[w]
    if w[0]==0 and w[-1]==1:
        assert len(w)==5
        return mono(-1).times(base[tuple(1-i for i in reversed(w))])
    mix = shuffle((1,),w[1:]) if w[0]==1 else shuffle((0,),w[:-1])
    answer = mono(0)
    for v,n in mix.items():
        if v!=w:
            answer = answer.plus(mono(Q(-n,mix[w])).times(at_one(v)))
    return answer


CF = mono(Q(1,2),nc=1).plus(mono(Q(-1,2),nc=-1))
B0 = mono(Q(11,6),nc=1).plus(mono(Q(-1,3),nf=1))


@lru_cache(None)
def splitting(index,loop,power):
    data = json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf8'))
    result = mono(0)
    for h,k,cf,ca,nf,pi,u,v,w,c in data['LOOP'+str(loop)][index]:
        if h!=power:
            continue
        pre = mono(Q(c)/(2**nf),s=k,m=pi%2,p=pi,a=u,b=v,nc=ca,nf=nf)
        for _ in range(cf):
            pre = pre.times(CF)
        for i in range(len(w)+1):
            coeff = mono(w=tuple(1-j for j in w[:i]))
            result = result.plus(pre.times(coeff).times(at_one(tuple(w[i:]))))
    return result


@lru_cache(None)
def one_loop_form_factor():
    # Time-like quark form factor in alpha_s/(2*pi) with S_e stripped.
    # log(cGamma*exp(i pi e)) has no real linear term.
    zeta = [None,None,mono(Q(1,6),p=2),mono(a=1),mono(Q(1,90),p=4),mono(b=1)]
    logs = [None,mono(m=1,p=1)]+[
        mono(2+(-1)**k-2**k).times(zeta[k]) for k in range(2,6)]
    exp = [mono()]
    for n in range(1,6):
        p = mono(0)
        for k in range(1,n+1):
            p = p.plus(logs[k].times(exp[n-k]))
        exp.append(mono(Q(1,n)).times(p))
    out = {}
    for n in range(6):
        t = mono(0)
        for k in range(n+1):
            coef = (1 if k==0 else Q(3,2) if k==1 else 2**k)
            t = t.plus(mono(-coef).times(exp[n-k]))
        out[n-2] = CF.times(t)
    return out


def guan(index,loop,power):
    # Predict Re [e^power log z] of the renormalized amplitude.
    p = power-1
    if loop==1:
        return mono(-2).times(splitting(index,1,p))
    out = mono(-8).times(splitting(index,2,p))
    out = out.plus(mono(3).times(B0).times(splitting(index,1,p+1)))
    for i,g in one_loop_form_factor().items():
        out = out.plus(mono(-2).times(g).times(splitting(index,1,p-i)))
    return out


def one_color(t,zero_log=False):
    # Additional independent log^0 check in the C_A^2 projection.
    out = defaultdict(Q)
    for (j,r,s,m,p,a,b,w,h,nc,nf),c in t.items():
        if not nf and (not zero_log or not h):
            out[j,r,s,m,p,a,b,w,0,0,0] += c
    return Jet(out)


def const_prediction(index,loop,power):
    if loop==1:
        t = mono(2).times(splitting(index,1,power))
        return one_color(t).plus(mono(Q(-11,12) if power==-1 else 0))
    t = mono(4).times(splitting(index,2,power))
    t = t.plus(mono(Q(-11,2)).times(splitting(index,1,power+1)))
    return one_color(t).plus(mono({-1:Q(-17,24),-2:Q(121,96)}.get(power,0)))


def reduce_jet(t,complex_parts=False):
    # Clear a common y^r (1-y)^s denominator, then reduce as exact
    # polynomial coefficients. The one-loop square needs both components.
    groups = defaultdict(list)
    for (j,r,s,m,p,a,b,w,log,nc,nf),c in t.items():
        if not m or complex_parts:
            groups[j,p,a,b,w,nc,nf,m].append((r,s,c))
    Y = Poly([0,1])
    X = Poly([1,-1])
    for key,rows in groups.items():
        r0 = min(r for r,s,c in rows)
        s0 = min(s for r,s,c in rows)
        poly = sum(c*(Y**(r-r0))*(X**(s-s0)) for r,s,c in rows)
        if poly:
            yield key,r0,s0,poly


def effective(label,loop,power):
    pieces = []
    for n in (1,2,3):
        name = label+str(n)
        raw = parse(expansion(name,loop).get(power,'0'))
        assert raw.d<=(3 if label=='gamma' and n!=3 else 2), (name,raw.d)
        pieces.append(raw)
    a,b,c = pieces
    def scale(t,dj,dy):
        return Jet({(j+dj,r+dy,s,m,p,x,y,w,h,nc,nf):-coef/4
                    for (j,r,s,m,p,x,y,w,h,nc,nf),coef in t.items() if j+dj<=0})
    if label=='alpha':
        eff = scale(c,1,1).plus(scale(a.plus(b,-1),1,2))
    else:
        eff = scale(c,1,1).plus(scale(b.plus(a,-1),2,1))
    return eff,[t.d for t in pieces]


def verify():
    result = {}
    for label,idx in [('alpha',1),('gamma',0)]:
        records = []
        for loop in (1,2):
            for power in range(-2*loop,7-2*loop):
                eff,poles = effective(label,loop,power)
                ln = Jet({k:c for k,c in eff.items() if k[8]})
                expected = guan(idx,loop,power)
                diff = list(reduce_jet(ln.plus(expected,-1),loop==1))
                assert not diff, ('log',label,loop,power,diff[:2])
                fixed = None
                if power<=3-loop:
                    direct = one_color(eff,zero_log=True)
                    delta = list(reduce_jet(direct.plus(const_prediction(idx,loop,power),-1)))
                    assert not delta, ('const',label,loop,power,delta[:2])
                    fixed = len(list(reduce_jet(direct)))
                records.append(dict(loop=loop,epsilon=power,input_pole_bounds=poles,
                        spurious_and_mismatch_terms=len(diff),
                        matched_basis_count=len(list(reduce_jet(ln,loop==1))),
                        additional_constant_count_CA_only=fixed))
        result[label] = dict(helicity_index=idx,orders=records)
        print(label,[x['matched_basis_count'] for x in records],flush=True)
    return result
