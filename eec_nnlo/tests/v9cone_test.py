from v9cone import *
from v9cone_split import mass,T
from v9cone_integrated import stripped,mp
def load(name):return json.loads((root/'results'/('v9cone'+name+'.json')).read_text())
v=load('')
assert sum(sum(a['rank_certificate'].values())for a in v['sources'].values())==9490
assert all(set(a['rank_certificate'])<={'all_q','constant_plus_two'}for a in v['sources'].values())
W=rays(*v['params'])
A=pencil(W,[6,7,12,28,24,17],[.09,.18,.17,.15,.22,.19])
assert abs(fd(A,v['h'],32)/fd_direct(A,v['h'],24)-1)<1e-9
assert max(c['relative']for q in v['sources'].values()for c in q['cases'])<1e-10
assert sum(c['raw']for c in load('_split').values())==22263
assert max(c['max_scaled_gauss_error']for c in load('_face')['checks'])<1e-9
assert len(load('_integrated')['points'])==9
for z,d in load('_integrated')['points'].items():
    mp.dps=40
    for col,f in zip(d['single_minus_independent'],[4,4,4,0,0]):
        assert abs(mp.mpf(col[0])-f*stripped(mp.mpf(z)))<mp.mpf('1e-10')
print('v9cone positive angular pencil, single-collinear certificates and extension model passed')
# Exact measured-parent Jacobian and positive-base monomial identities.
import sympy as sy
x,z,t,y1=sy.symbols('x z t y1',positive=True)
y=t*y1
a=z*(y1-y)/(1-z*y)
A=x*(1-z*y);B=y*(1-z*x);M=1-x-y+z*x*y;M1=1-x-y1+z*x*y1
Z=M*z*x*y/(A*B)
jac=sy.Matrix([y,a]).jacobian([y1,t]).det()
assert not sy.cancel(jac+z*y1/(1-z*y))
assert not sy.cancel((Z-a)/(Z*(1-a))-M1/(M*(1-a)))
# Separate constant and h-dependent positive factors of the ratio.
assert not sy.cancel((x*y)**2*M**2*a*(1-a)**2*M1/(M*(1-a))/(B*Z*(1-a))-(x*y1)**2*M1*t*(1-t))
assert not sy.cancel((-jac)/(M*a*(1-a))*M*(1-a)/M1-1/(M1*(1-t)))
