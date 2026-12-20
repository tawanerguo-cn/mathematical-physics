from v11a_build import check,ROOT
import json
q=json.loads((ROOT/'results/v11a.json').read_text())
assert q['check']==check()
assert len(q['random'])==256 and sum(x!=0 for x,y,z in q['random'])>=200
assert max(t[-1] for t in q['random'])<1.e-11
assert len(q['interior'])==20
for w,j,v,m in q['interior'][3::4]:
    assert j==13 and abs(v)<3.e-8 and m<.002
for a,b in zip(q['scaled'][::4],q['scaled'][3::4]):
    assert a[0]==b[0] and b[-1]<.002*a[-1]
print("D40: exact pole decomposition, replacement and interior limits passed")
# Axes of DAK2 on the collinear reference configuration, arbitrary interpolation weights.
from v9a_cert import double,s,add,mul
import inspect
import sympy as sp
x,y,r,t=sp.symbols('x y r t')
env=dict(s=s,add=add,mul=mul,r0=r,q0=t)
raw=inspect.getsource(double)
raw=raw[:raw.index('    r=')]+'    r,q=r0,q0\n'+raw[raw.index('    h='):]
exec(raw.replace('assert h>0','assert sp.cancel(h)==1').replace('h.sqrt()','sp.Integer(1)'),dict_env:=dict(env,sp=sp))
plus=mul(sp.Rational(1,2),(0,0,1,1))
minus=mul(sp.Rational(1,2),(0,0,-1,1))
for a in (0,1):
    for b in (0,1):
        q0=[mul(1-a*x-b*y,plus),mul(x,plus if a else minus),mul(y,plus if b else minus),mul(1-(1-a)*x-(1-b)*y,minus)]
        m,n=dict_env['double'](*q0)
        assert all(sp.cancel(u-v)==0 for u,v in zip(m,plus))
print('DAK2 longitudinal axes passed')
