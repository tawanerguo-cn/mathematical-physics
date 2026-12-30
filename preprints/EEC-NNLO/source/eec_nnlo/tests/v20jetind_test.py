"""Rebuild the full rational reduction and compare to independently integrated rows."""
import json,sympy as s
from collections import defaultdict
from v20jetind_reduce import read,angular,results,reduce_all
from v20jetind_check import angular_check
tab=angular(read())
assert len(tab)==776
A=reduce_all(tab)
R=json.loads((results/'v20jetind_rows.json').read_text(encoding='utf8'))
assert {(o,J,c,k):list(map(str,v.coeffs()))for (o,J,c,k),v in A.items()}=={(o,tuple(J),c,k):w for o,J,c,k,w in R}
ans=json.loads((results/'v20jetind.json').read_text(encoding='utf8'))
assert ans['powers']==list(range(-5,2))
terms=defaultdict(lambda:[s.S.Zero]*7)
for J,c,P,f in ans['terms']:
    for k,y in enumerate(P):terms[c][k]+=s.sympify(y)
for c,P in ans['values'].items():
    assert all(s.expand(s.sympify(x)-terms[c][j])==0 for j,x in enumerate(P))
    assert P[:2]==['0','0']
    assert not any(token in x for x in P for token in ['log(','polylog(','G0'])
assert ans['values']['FAf'][2]=='-8/45'
integrals=json.loads((results/'v20jetind_check.json').read_text(encoding='utf8'))
assert integrals[-1]['maximum']<1e-8
for row in integrals[-1]['rows']:
    J,c=row['J'],row['c']
    exact=next(n for j,k,Y,n in ans['terms']if k==c and j==J)
    assert max(abs(v-float(w))/(1+abs(float(w)))for v,w in zip(row['values'],exact))<1e-8
assert angular_check(1.31,.36,.83,1.17,12)['max_scaled']<1.e-11
print('K3q;4 I=(7,11), 1730 records, rational reduction and independent checks OK.')
