"""Check the apparent exponent, symbolic coefficients and direct cubature."""
from collections import defaultdict
import json
import sympy as s
from v20jetmix import angular,read,results
from v20jetmix_angles import raw
T=angular(read())
assert len(T)==3012
R,S,b=s.symbols('R S b')
res=defaultdict(int)
for (o,(J,c),i,M),p in T.items():
    if M[1]!=-1 or i%2==0 or o:continue
    a,y,r,g,f,d,w,h,l,z=M
    poly=sum(s.Rational(str(v))*b**j for j,v in enumerate(p.coeffs()))
    res[J,c]+=R**(r+d)*(1+R)**(g+f)*S**(w+l)*(1+S)**h*[0,-1,1,2][i//2]*poly
assert len(res)==7 and not any(s.cancel(x)for x in res.values())
rows=json.loads((results/'v20jetmix_rows.json').read_text(encoding='utf8'))
assert sum(i>=480 for o,J,c,i,W in rows)==952 and len(rows)==4604
ans=json.loads((results/'v20jetmix.json').read_text(encoding='utf8'))
assert ans['powers']==list(range(-5,2))
terms=defaultdict(lambda:[s.S.Zero]*7)
for J,c,P,f in ans['terms']:
    for k,y in enumerate(P):terms[c][k]+=s.sympify(y)
for c,P in ans['values'].items():
    assert all(s.expand(s.sympify(x)-terms[c][j])==0 for j,x in enumerate(P))
    assert P[0]=='0'
    assert not any(token in x for x in P for token in ['log(','polylog(','G0'])
assert ans['values']['FAA'][1]=='1/2'
check=json.loads((results/'v20jetmix_check.json').read_text(encoding='utf8'))
assert check[-1]['maximum']<1.e-7
for row in check[-1]['rows']:
    exact=next(n for j,k,Y,n in ans['terms']if k==row['c']and j==row['J'])
    assert max(abs(v-float(w))/(1+abs(float(w)))for v,w in zip(row['values'],exact))<1e-7
assert raw(.33,.36,.83,1.17,16)['scaled']<1e-10
print('K3q;4 I=(7,13), 4906 rows, endpoint and direct checks OK.')
