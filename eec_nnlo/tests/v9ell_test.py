from v9ellchart import verify,root,json
from v9ellfinite import np,laurent,angular
from v9ellpole import analytic,mp
from v9ellcross import calc
mp.dps=50
def read(tag):return json.loads((root/f'results/v9ell{tag}.json').read_text())
fan=read('fan')
assert fan['cells']==938332 and fan['common_minima'] and fan['volume_all_one']
for z,row in read('finite')['rows'].items():
    assert abs(float(analytic(z))/row['high'][0]-1)<1e-10
    assert row['scaled_difference']<5e-9
assert np.allclose(laurent(.5,76,100),read('finite')['rows']['0.5']['high'],rtol=1.e-6,atol=1e-10)
for t in (.12,.5,.86):
    J=angular(np.array([t]),np.array([1-t]),210).ravel()
    residual=[abs(calc(t,d,185)-np.polynomial.polynomial.polyval(d,J)/d**3) for d in (.02,.01)]
    print(t,J,residual)
    assert residual[1]<.68*residual[0]
verify(16)
print('Direct-angle fan and crossed term through epsilon^0 checked')
