from singlet_series3 import *
from sbox3 import read as coeff
from sbox3_check import calc,kin,event
from singlet_rr3 import termsS,softcoeff
from phase_mom3 import F
import singlet_box
mp.dps=60
assert len(termsS())==52 and softcoeff(1)==F(1,4)
c=coeff()
assert len(c)==18,len(c)
x=event(11)
assert abs(calc(kin(x),c)/singlet_box.kernel(x)-1)<mp.mpf('1e-46')
quad=load('sbox3_quad')
assert max(quad['direct'][-1]['relative'].values())<1e-11
for line in load('srr3_check'):assert line['error']<1e-10
p=row('0.5')
assert abs(p['F']/mp.mpf(load('s4v3_common_1_1')['nine_z']['0.5']['both'])-1)<mp.mpf('1e-30')
assert abs(p['Gs']/mp.mpf(load('s4m3_1_1_1')['nine_z']['0.5']['sum']['both'])-1)<mp.mpf('1e-29')
for k in ('qq','gg','qg'):
    assert abs(p['box_'+k]/mp.mpf(quad['analytic'][k])-1)<mp.mpf('1e-28')
for n in (1,2,3,4,5,6):
    d=load('s4m3_%d_%d_%d'%(n,n,n))
    assert len(d['nine_z'])==9
print('singlet scalarization, 52 trees, exact kernels and regulated angular projections OK')
