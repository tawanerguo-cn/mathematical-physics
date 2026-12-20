"""Grouped, local and integrated checks for the hard triangle projection and pole controls."""
from v20angtri import exact,root,np,json,evaluate
from v20angtri_check import compare
def read(name):
    return json.loads((root/'results'/('v20ang'+name+'.json')).read_text(encoding='utf8'))
tri=read('tri')['orders']
assert len(tri)==3
a=tri[-1]
def f(x):return np.asarray(x['sum'])
assert np.max(abs(np.asarray(a['flag']).sum(0)-exact()))<6e-4
assert np.max(abs(f(a)-f(tri[-2])))<.013
for kind in (0,1):
    raw=evaluate(kind,.52,.18,.25,[-.11,.35])
    split=sum(evaluate(kind,.52,.18,.25,[-.11,.35],k) for k in (1,10,18,26,12,20,28))
    assert np.max(abs(raw-split))<1e-11
    x,y,e=compare(kind,.37,.61,.24,.55,.000002)
    assert np.max(e)<5e-5
pts=read('tri_check')
assert len(pts['tests'])==12 and len(pts['points'])==10
assert max(max(t['scaled'])for t in pts['tests']if t['t']<1e-5)<2e-5
table=read('tri_assemble')['points'];data=read('points')['points']
for x,t in table.items():
    pole=np.asarray(t['triple'])[:,0]+t['pair_pole_by_difference']
    assert max(abs(pole-data[x]['less_flags_pole_nlo']))<2e-10
reps=read('cv_replicas')
assert len(reps['runs'])==8
for d in reps['runs']:
    x=d['z'];j=d['means'];a=d['known']
    test=d['raw']+18*(j[1]+j[2]-a[1]-a[3])+130*(j[0]-a[0])
    assert abs(test-d['pole_only'])<1e-8
    if x!='C':assert 'controlled' not in d
print('Triple angular constants, local CDR slope, and pole control checks passed')
