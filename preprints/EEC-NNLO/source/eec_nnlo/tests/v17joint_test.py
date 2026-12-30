"""Minimal direct and stored checks. PYTHONPATH=build/lib:src."""
from v17joint_check import liftcheck,marked
from v17joint_match import raw
from v17joint import mp,root,json,np,projection,value,series
mp.dps=38
def read(tag):
    return json.loads((root/('results/v17joint'+tag+'.json')).read_text())
v=read('')['points'];w=read('_match')['points'];q=read('_local');u=read('_check')
assert len(v)==len(w)==9 and len(q['mixed'])==36 and len(q['single'])==8
for z,r in v.items():
    t=w[z];T=r['T']
    assert max(abs(np.array(r['full'])[:,0]/T-[-4/3,-8/9,-1/9,0,0]))<1e-11
    assert max(abs(np.array(r['endpoints_removed'])[:,1]/T-[4,40/9,11/9,-8/9,-4/9]))<1e-11
    assert t['max_scaled']<3e-11 and max(u['angular_scaled'][z])<5e-10
assert max(max(max(i['scaled']),i['residue_error'])for i in q['mixed']if i['w']==1e-9)<3e-7
assert max(i['err']for i in q['single']if i['r']<=1e-7)<2e-4
for a in (.023,.4,1.):
    assert liftcheck(a,.16,.25)['scaled_b2']<1e-11
assert marked(.25)['max_abs']<1e-12
z=mp.mpf('.5')
r=series(lambda b:value(b,z),16,'.013').reshape(4,5,5)
for k,y in zip(['full','endpoints_removed'],[r[0]-r[1],r[2]-r[3]]):
    assert np.max(abs(y-v['0.5'][k])/(1+abs(y)))<1e-10
raw(z,mp.mpf('.24'))
print('PASS invariant support, mixed projection and daughter box transfer')
