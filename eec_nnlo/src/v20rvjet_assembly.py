"""Disjoint join of all available bare real-virtual collinear projections."""
import json
import sys
import re
from collections import Counter
import sympy as s
from v20rvjet_scalar import rows,results
P=tuple(range(-6,2))
PRIMARY=('FFF','FFA','FAA')
PENT=(0,1,3,7,15)
INPUTS=('v20jrplain','v20jrrot','v20jreik','v20rvjet_box')
def fetch(name):
    return json.loads((results/(name+'.json')).read_text(encoding='utf-8'))
def index(k):
    c,E,M=k
    return c,tuple(E),tuple(M)
def A3(r):
    assert all(int(p) in P for p in r)
    return {p:s.sympify(r.get(str(p),'0'))for p in P}
def convert(r):
    return {p:s.expand(16*(-1 if p%2 else 1)*r[p])for p in P}
def build(extra=()):
    keys=[(c,E,M)for c,E,M,P0 in rows()]
    full=set(keys)
    assert len(keys)==len(full)==624
    required=Counter(k[0]for k in full)
    D={};covered={}
    for source in INPUTS+tuple(extra):
        data=fetch(source)
        L=list(map(index,data['families']))
        assert L and all((c,E,M)in full and c in PRIMARY and (M==PENT)==(source in extra)for c,E,M in L)
        for k in L:
            if k in covered:raise ValueError(('duplicate',k,source,covered[k]))
            covered[k]=source
        A={c:A3(v)for c,v in data['A3_RV_b'].items()}
        assert {k[0]for k in L}==set(A)
        D[source]=A
    assert len([k for k in covered if k[-1]!=PENT])==504
    assert all(k in covered for k in keys if k[0]in PRIMARY and k[-1]!=PENT)
    for c in ('FFf','FAf','Fff'):
        name='v20end_barnes' if c=='Fff' else 'v20rvjet_exact_'+c
        V=fetch(name)
        L=[k for k in keys if k[0]==c]
        if c=='Fff':
            e=s.Symbol('e')
            h=s.sympify(V['3']['K'],locals={'e':e})
            W={p:h.coeff(e,p)*s.Rational(-1 if p%2 else 1,16) for p in P}
            assert len(L)==3 and s.expand(h-sum(t*e**p for p,t in convert(W).items()))==0
        else:
            W=A3(V['A3_RV_b'])
            assert convert(W)==A3(V['K3q3_epsilon'])
            if c=='FAf':
                J=[index(k)for group in V['families_by_class'].values()for k in group]
                assert len(J)==len(set(J))==len(L) and set(J)==set(L)
            else:assert sum(V['families'].values())==len(L)
        D[name]={c:W}
        for k in L:covered[k]=name
    missing=sorted(full-set(covered))
    C=Counter(k[0]for k in covered)
    values={c:{p:s.expand(sum(a[c][p]for a in D.values()if c in a)) for p in P}for c in required}
    complete={c:t for c,t in values.items()if required[c]==C[c]}
    partial={c:t for c,t in values.items()if c not in complete}
    symbols={str(x) for U in complete.values()for v in U.values()for x in v.free_symbols}
    assert all(re.fullmatch(r'G[01M]{1,7}',x)or re.fullmatch(r'Gx[01MH]{1,7}',x)for x in symbols),symbols
    return dict(scope='Bare K3q3 real-virtual cut. Only colors with all families enter K3q3_epsilon. Subtotals for other colors omit missing_families.',required_count=dict(required),covered_count=dict(C),source_count=dict(Counter(covered.values())),missing_families=missing,
                A3_RV_b=complete,K3q3_epsilon={c:convert(U)for c,U in complete.items()},
                subtotal_A3_RV_b=partial,subtotal_K3q3_epsilon={c:convert(U)for c,U in partial.items()})
if __name__=='__main__':
    default=('v20jpent_answer',) if (results/'v20jpent_answer.json').exists() else ()
    if not sys.argv[1:]and (results/'v20jpent_last.json').exists():
        from v20rvjet_complete import allcolors
        out=allcolors()
    else:out=build(tuple(sys.argv[1:])or default)
    print('covered',out['covered_count'],'missing',len(out['missing_families']))
    print('subtotals',out['subtotal_K3q3_epsilon'])
    (results/'v20rvjet_assembly.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf8')

