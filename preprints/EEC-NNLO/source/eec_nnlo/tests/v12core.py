from v12angles import *
from v12pair import compute
from v12soft import closed
import csv
out=compute()
assert out==json.loads((root/'results/v12pair.json').read_text())
assert out['sum']==['0']*4
g=json.loads((root/'results/v12gluino.json').read_text())
for t in ('Dr_after_exchange_removal','Dv_minus_average'):assert list(map(int,g[t]))==[0]*4
r=pts('v12angles');d=pts('v12finite')
assert len(r)==9 and r.keys()==d.keys()
for z,w in r.items():
    vv=np.array(w['VV'])
    assert w['scaled_sum']<1.e-12
    assert np.max(abs(np.array(w['RR'])+w['RV']+vv)/(1+abs(vv)))<1.e-10
    assert max(abs(np.array(w['RR'])[5]))<1.e-12
    assert np.max(abs(np.array(w['route_difference'])))/(1+abs(vv[0,0]))<1.e-9
    assert d[z]['scaled']<1.e-16
    np.testing.assert_allclose(np.array(pts('ibp_raw')[z]['total'],float)+d[z]['real3']+d[z]['virt3'],d[z]['three_body'],rtol=2e-9,atol=2e-9)
for row in csv.DictReader((root/'results/singlet_pole_48.csv').open()):
    assert abs(float(row['RR_single_pole'])+float(row['RV_single_pole']))<1e-14
from v12finite import angle
w=calc(.5)
np.testing.assert_allclose(w['RR'],r[.5]['RR'],rtol=1e-10,atol=1e-9)
np.testing.assert_allclose(angle(.5)['three_body'],d[.5]['three_body'],rtol=1e-10)
o=json.loads((root/'results/v12soft.json').read_text())
assert str(closed()[0])==o['exact']
assert abs(mp.mpf(str(closed()[1]))-mp.mpf(o['integral_dS_Q1']))<mp.mpf('1e-29')
print('Connected poles, third antenna, projected and finite schemes, soft primitive passed')
# Independent Euler representation of the log-weighted regular collinear kernels
from v10match import parts
with mp.workdps(55):
    def shifted(b):
        q,g,p,r,t,d,v=parts(b)
        return (r-q,t-q,d-g,v-p)
    h=mp.mpf('1e-13')
    num=[(x-y)/(2*h) for x,y in zip(shifted(h),shifted(-h))]
    ref=[-2*mp.zeta(2)+mp.mpf(5)/4,mp.mpf(7)/4,-mp.zeta(2)+mp.mpf(67)/36,-mp.mpf(13)/18]
    print('collinear derivatives',num)
    assert max(abs(a-b)for a,b in zip(num,ref))<mp.mpf('1.e-22')
for z,t in pts('v12ledger').items():
    assert t['Fff']['pole_difference']<1e-9 and t['Fff']['scaled']<1e-9
    assert t['full_C'] is None
print('Fff reconstructed with finite scheme shift and one UV insertion passed')
