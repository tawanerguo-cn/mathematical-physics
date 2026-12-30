"""Quick checks on the algebraic and analytic conditional integration."""
from v8period import *
import v8alphabet,v8split,v8prym,v8hermite
def data(n):return json.loads((root/('results/v8'+n+'.json')).read_text())
ctx.prec=480
K=load()
lo,hi=bounds(*K);r=data('period')
assert Q(r['lower'])==lo and Q(r['majorant'])==hi
rho=arb(3)/2
EE=Ell()
err=4*EE.M[0]*arb(hi/lo)*rho**(1-2*r['N'])/(rho-1)
assert err.overlaps(arb(r['error'])) and err<arb('1e-35')
B,M=K
for c in colors:
    y=arb(r['values'][c])
    assert y.rel_accuracy_bits()>110
    assert abs(y-arb(data('iter')['checks'][c][0]))/(1+abs(y))<arb('1e-30')
n=arb(3)/8
F=[(f,int(j)) for f,j in B.factor()[1] if f.degrees()[2]]
D=nodes_T(B,n);C=[nodes_T(M[c],n) for c in colors]
a,b,c,d,*_=shape_data(sample())
N=145
ts=[(b+c+(c-b)*(arb(2*j+1)/(2*N)).cos_pi())/2 for j in range(N)]
ww=[arb.pi()/(N*((p-a)*(d-p)).sqrt()*arb_poly(D)(p)) for p in ts]
for row,u in zip(C,EE.value(F,n,C,D)):
    y=arb_poly(row)
    assert abs(sum(z*y(p) for p,z in zip(ts,ww))-u)<arb('1e-45')
assert v8alphabet.structural()==data('alphabet')['model']
v8split.check(False)
H=data('hermite');T=data('trace')
for col,row in H.items():
    fields=tuple(map(v8hermite.pol,T['colors'][col]['R'])) if col!='SU3' else v8hermite.combine(T['colors'])
    v8hermite.verify(*fields,v8hermite.pol(T['F']),tuple(map(v8hermite.pol,row['G'])),
       [tuple(map(v8hermite.pol,u)) for u in row['poles']],list(map(Q,row['compact'])),Q(row['infinity']))
assert [data('split')['projections'][k]['SU3']['finite_pairs'] for k in ['15','23','27']]==[48,48,47]
for c,v in data('corner').items():
    assert Q(v[2])==(0 if c.split('_')[0] in ('S','FAf') else Q(2,3))
assert len(data('ideal'))==4 and len(data('double'))==6
print('Six colors, kernel bounds, Hermite, complete elliptic and iterated integration, 162 residue weights passed')
from v8dcangle import kernel,mp,stripped
mp.dps=45
for z,tbl in data('dcangle')['points'].items():
    base=kernel(mp.mpf(z),mp.zero)
    assert abs(stripped(z)/base-1)<mp.mpf('1e-35')
    for i,j,k in [(0,0,4),(1,0,8),(2,1,-mp.mpf(8)/3)]:
        assert abs(mp.mpf(tbl['coeffs'][i][j])/base-k)<mp.mpf('1e-26')
print('Nine LO limits and independent-pair extension pole formulas passed')
