from v10joint import check,root,json
from v10validate import high,folds
from v10ibp import simp,reduce
from v10spectator import test,witness_caps,test_dimension
from v10forest import integral,mp
from v10sub import run
from v10exact import num,s
def get(s):return json.loads((root/f'results/v10{s}.json').read_text())
assert check()==get('joint')
folds();high()
assert simp(*reduce())==get('ibp')
assert run()==get('sub')
mp.dps=36
for key,v in integral(30).items():
    ref=get('sub')[key]['remainder'][2:]
    assert max(abs(q-num(s.sympify(w))) for q,w in zip(v,ref))<2.e-5
for k,v in get('exact')['kernels'].items():
    assert max(map(abs,v['delta']))<1.e-10
assert len(get('match')['points'])==9
assert max(float(q['high_pole_check']) for q in get('match')['points'].values())<1.e-20
test()
assert len(witness_caps())==5
assert len(test_dimension())==27
r=get('fix')
assert len(r)==25
for x in r[4::5]:
    assert x['h']==1e-13 and abs(x['mean'][1])>.25
    assert abs(x['mean'][3])<1.e-7 and x['peak'][3]<.002
print('v10 joint tensor, symbolic IBP, analytic subtractions, angular averages and high poles OK')
from v10boundary import test as boundary_test
assert len(boundary_test())==18
bd=get('boundary')['points']
assert len(bd)==9 and max(float(r['closure']) for r in bd.values())<2e-23
for key,r in bd.items():
    for name,t in r['colors'].items():
        full=get('match')['points'][key]['colors'][name]['double_soft']
        for x,y,z,d,u in zip(*[map(mp.mpf,q) for q in (t['same'],t['different'],t['tc_ds'],t['same_minus_tc_ds'],full)]):
            assert abs(x-z-d)<mp.mpf('1e-18')*(1+abs(x)+abs(z))
            assert abs(x+y-u)<mp.mpf('1e-18')*(1+abs(x)+abs(y))
print('double-soft partition and boundary identity OK')
