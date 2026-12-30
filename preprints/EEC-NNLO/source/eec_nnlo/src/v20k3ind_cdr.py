"""Spin-averaged CDR cross-check against DGJ arXiv:1411.3587, Appendix A.

Compare the printed formula as is. Evaluate a *separate* analytic difference,
never using it to alter the chosen amplitudes, cuts or physical spectrum.
"""
from __future__ import annotations
import ast
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial
import json
import re

import sympy as s
from v20k3ind_source import ROOT, dgj_tex
from v20k3ind_vector import at_one, shuffle

N,f,z,e,B,H1 = s.symbols('N f z e Z2 H1')
cf = (N-1/N)/2
P0 = cf*((1+(1-z)**2)/z-e*z)
b0 = (11*N-2*f)/6
K = (s.Rational(67,18)-B)*N-5*f/9


def parse_math(t):
    tokens = re.findall(r'H[0-9]+|Z[0-9]|[Nfez]|\d+|[()+\-/^]',t)
    assert ''.join(tokens)==t
    text = ''
    for i,v in enumerate(tokens):
        if i and re.match('[HZNfez0-9(]',v) and re.search(r'[HZNfez0-9)]$',tokens[i-1]):
            text += '*'
        text += '**' if v=='^' else v

    def visit(node):
        if isinstance(node,ast.Name):
            return s.Symbol(node.id)
        if isinstance(node,ast.Constant) and type(node.value) is int:
            return s.Integer(node.value)
        if isinstance(node,ast.UnaryOp) and isinstance(node.op,ast.USub):
            return -visit(node.operand)
        if isinstance(node,ast.BinOp):
            a,b = visit(node.left),visit(node.right)
            if isinstance(node.op,ast.Add):
                return a+b
            if isinstance(node.op,ast.Sub):
                return a-b
            if isinstance(node.op,ast.Mult):
                return a*b
            if isinstance(node.op,ast.Div):
                return a/b
            if isinstance(node.op,ast.Pow):
                assert b.is_Integer and 0<=b<=5
                return a**b
        raise ValueError(ast.dump(node))
    return visit(ast.parse(text,mode='eval').body)


def parse_tex(t,letter):
    t = t[t.index(letter+'_{gq}'):t.index(letter+'_{qq}')]
    t = re.sub(r'\\phantom.*\n','',t)
    t = re.sub(r'\\(?:begin|end)\{align\}|\\(?:nonumber|bigg?|Bigg?|left|right)|\\,|\\\\|%.*\n|[&\s]','',t)
    t = t.replace(r'\eps','e').replace('N_f','f')
    t = re.sub(r'\\zeta_([0-9]+)',r'Z\1',t)
    t = re.sub(r'H_\{([0-9,]+)\}|H_([0-9])',
               lambda m:'H'+(m[1] or m[2]).replace(',',''),t)
    t = t.replace('[','(').replace(']',')')
    t = re.sub(r'\\frac\{([^{}]+)\}\{([^{}]+)\}',r'((\1)/(\2))',t)
    # V_{gq}^{(2,2)} has one unclosed N[...] bracket at a page break.
    # Only restore the mathematical grouping before the N_f color block.
    splice = '3410)/(243z)))+f'
    if letter=='V':
        assert t.count(splice)==1
        t = t.replace(splice,'3410)/(243z))))+f')
    lines = re.split(r'[UV]_\{gq\}\^\{\(2,\d\)\}\(z,e\)=',t)[1:]
    assert len(lines)==3
    return [parse_math(v.split(r'+\ord')[0]) for v in lines]


def printed():
    u,v = [parse_tex(t,a) for t,a in zip(dgj_tex(),'UV')]
    r1 = (N**4-1)/(8*N**2)*((2-z)*(1+2*e+4*e**2+8*e**3)+z)
    # Tuples k,l,a denote z^(-k e) (1-z)^(l e) a.
    parts = [(k,0,x*P0+y) for k,x,y in zip([2,1,0],u,v)]
    parts.extend([(2,2,(N*b0/(4*e**3)-N*K/(2*e**2))*P0),
                  (1,1,-N/e**2*(1+e**2*B)*r1),
                  (0,0,-N/e**2*b0*P0*H1)])
    return parts


def difference():
    # Analytic discrepancy *after* stripping (cGamma/2)^2 and the phase.
    # Its decomposition is a choice of basis, not a source erratum.
    H11,H2,Z3 = s.symbols('H11 H2 Z3')
    return [(2,2,-3*N*b0/(4*e**3)*P0),
            (0,0,(N-2*cf)*b0/e**2*P0*H1),
            (1,0,-2*N**2/e**2*(3*H11+H2)*P0),
            (1,0,3*e*cf*N**2*Z3)]


def decode(h):
    t = tuple(int(x) for x in str(h)[1:])
    assert min(t)>=1
    return sum(((0,)*(i-1)+(1,) for i in t),()),(-1)**len(t)


def normalization():
    # cGamma^2 cos(2 pi e) through e^5.
    g = [s.Integer(1)]
    for j in range(1,6):
        g.append(sum((4+2*(-1)**h-2**(h+1))*s.zeta(h)*g[j-h]
                     for h in range(2,j+1))/s.Integer(j))
    return [s.expand(sum(g[j-2*l]*(-4*s.pi**2)**l/factorial(2*l)
                         for l in range(1+j//2))) for j in range(6)]


def project(parts):
    # Coefficients of z*cGamma^2 cos(2 pi e) P_{gq}^{(2)}.
    out = defaultdict(list)
    counts = []
    for k,a,m in parts:
        items = s.Add.make_args(s.expand(m))
        counts.append(len(items))
        for t in items:
            powers = t.as_powers_dict()
            p = int(powers[e])
            if p>1:
                continue
            w = ()
            cc = t*z*e**(-p)
            for var,y in powers.items():
                if not y:
                    continue
                if str(var).startswith('H'):
                    assert not w and y==1
                    w,sg = decode(var)
                    cc = cc/var*sg
                elif str(var).startswith('Z'):
                    cc *= (s.zeta(int(str(var)[1:]))/var)**y
            # Each binary word from exponentiating the logs appears once.
            for j in range(2-p):
                for W in product((0,1),repeat=j):
                    l = W.count(0)
                    if (not k and l) or (not a and j>l):
                        continue
                    c = cc*(-k)**l*a**(j-l)
                    for w2,n in shuffle(w,W).items():
                        out[p+j,w2].append(c*n)
    result = defaultdict(list)
    pref = normalization()
    for (p,w),cs in out.items():
        t = s.expand(s.Add(*cs))
        for j in range(2-p):
            if pref[j]:
                result[p+j,w].append(t*pref[j])
    return result,counts


@lru_cache(None)
def endpoint(w):
    ans = s.Integer(0)
    for (j,r,t,m,p,a,b,u,h,nc,nf),c in at_one(w).items():
        assert not (j or r or t or m or u or h or nc or nf)
        ans += s.Rational(str(c))*s.pi**p*s.zeta(3)**a*s.zeta(5)**b
    return ans


def spin_trace():
    # At fixed x=1-z the tree helicities are proportional to (1,x).
    # The unpolarized CDR interference includes the -e outer product.
    result = defaultdict(list)
    x = 1-z
    for i,col in enumerate(json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf8'))['LOOP2']):
        for l,r,c,d,t,m,b,h,w,cc in col:
            val = 16*cf**(1+c)*N**d*(f/2)**t*s.pi**m*s.zeta(3)**b*s.zeta(5)**h*s.Rational(cc)
            for n in range(len(w)+1):
                v = val*endpoint(tuple(w[n:]))
                if not v:
                    continue
                u = tuple(1-y for y in w[:n])
                result[l,u].append(v*x**(r+2*i))
                if l<1:
                    result[l+1,u].append(v*x**r*(x-x**(2*i)))
    return result


def verify():
    D,counts = project(printed())
    adds,_ = project(difference())
    actual = spin_trace()
    keys = sorted(set(D)|set(actual)|set(adds))
    nonzero = defaultdict(int)
    for p,w in keys:
        diff = s.Add(*actual[p,w])-s.Add(*D[p,w])
        delta = s.expand(s.Add(*adds[p,w]))
        if delta:
            nonzero[p] += 1
        residual = s.cancel(diff-delta)
        assert residual==0, (p,w,residual)
    assert len(keys)==120
    return dict(expanded_block_sizes=counts, total_epsilon_word_pairs=len(keys),
                nonzero_raw_differences_by_epsilon=dict(nonzero),
                nonzero_residual_pairs=0,
                reference='arXiv:1411.3587, App. A. Compare after stripping (cGamma/2)^2 and the phase.',
                discrepancy='Guan CDR minus printed DGJ, multiplied by the gluon fraction, evaluated by difference() and project().',
                additional_epsilon1_after_poles='3*CF*CA**2*zeta(3)',
                associated_K3_pair_epsilon1='4*CF*CA**2*zeta(3)',
                associated_V0='-CF*CA**2*zeta(3)/12',
                associated_J3q='-4*CF*CA**2*zeta(3)/3')
