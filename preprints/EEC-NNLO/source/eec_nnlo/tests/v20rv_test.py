"""Regression of disjoint internal detector subset of 1+3 bare RV."""
import json
from v20rv_tkernel import evaluated,read,ctx, C
from v20rv_table import root,simple
from v20rv_run import folder
from v20rv_mrun import combine,configs
from v20rv_fuchs import gauss,B

ctx.prec=236
T=read()
assert len(T)==30451
assert not any(c=='FFf' and len(k)==3 for c,k,*rest in T)
assert sum(simple(k) for c,k,*rest in T)==6443
R=root/'results'
def get(name):return json.loads((R/f'v20rv_{name}.json').read_text(encoding='utf-8'))
z=get('manswer')
assert max(f for d in z['scaled'].values()for f in d.values())<5e-9
assert max(get('check')['rel'].values())<3e-5
assert max(e for d in get('tcheck')['values'].values()for e in d['scaled'].values())<5e-6
last=combine(*configs[-1])
for s,D in z['values'].items():
    for c,u in D.items():
        assert len(u)==7
        for v,w in zip(last[s][c],u):assert float(abs(v-C(w))/(1+abs(v)))<1e-22
ctx.prec=240
b=C('0.024')
ref=json.loads((folder/'n18_r0.024_N86_j0.json').read_text(encoding='utf-8'))['values']
q=evaluated(b,T,79,['0.5','C_parameter'],sector='simple')
assert max(float(abs(v/C(*ref[s][c])-1))for s,d in q.items() for c,v in d.items())<5e-13
# Synthetic continuation through negative first Euler exponent.
a,b,c,d,e=map(C,['1.34','2.43','3.66','-1.38','1.55'])
Y=gauss(a,b,c).euler(d,e,88)
for z,v in Y.values(['0.01','0.5','0.95'],88).items():
    true=C(z).hypgeom([a,b,d],[c,d+e])*B(d,e)
    assert float(abs(v-true))<1e-21
from v20rv_bquad import params,fastbases,bases
from v20rv_boxrun import combine as boxes, configs as box_cfg
box=get('banswer')
assert max(box['scaled'].values())<2e-12
assert max(get('bcheck')['values']['relative'].values())<5e-9
assert max(get('btail')['D10_relative'].values())<4e-9
assert max(get('bprojection')['relative'].values())<1e-24
for col,row in boxes(*box_cfg[-1]).items():
    for x,y in zip(row,box['values']['0.5'][col]):
        assert float(abs(x-C(y))/(1+abs(x)))<1e-22
ctx.prec=256
b=C('.018');s=C('.5','.3')
den,num,rec=params(b)
assert len(num)==60 and den.degree()==35
A=fastbases(b,s,130)
B1=bases(b,s+1,110)
for (d,row),x in zip(rec,B1):
    assert float(abs(sum(f(s)*v for f,v in zip(row,A))/d(s)/x-1))<1e-15
assert float(abs(C(box['all_1plus3']['0.5']['FFF'][3])))<1e-14
from v20rv_widerun import combine as allbox,configs as wcfg
from v20rv_fprun import combine as fp
from v20rv_angles import pieces,angular,halves
wide=get('wanswer')
fpt=get('fpanswer')
assert len(wide['all_1plus3'])==10
assert max(max(x.values())for x in wide['scaled'].values())<2e-12
assert max(max(x.values())for x in fpt['scaled'].values())<2e-12
assert max(fpt['cross_C_scaled'].values())<3e-21
assert max(max(x.values())for x in get('fpcheck')['scaled'].values())<2e-15
for fn,ref in [(allbox,wide),(fp,fpt)]:
    data=fn(*wcfg[-1])
    for name,D in data.items():
        for c,row in D.items():
            assert all(float(abs(v-C(x))/(1+abs(v)))<1.e-21 for v,x in zip(row,ref['values'][name][c]))
ctx.prec=240
b=C('.018');t=C(3.5,.5)
for i in range(3):
    A=pieces(b,t,i,93)
    for idx,z in [(0,'0.01'),(4,'0.5'),(8,'0.99')]:
        v=halves(A)[idx]
        y=angular(b,t+int(i==0),99,z)[i]*(C(z)*(1-C(z)))**b
        assert float(abs(v-y)/(1+abs(y)))<1.e-13
print('v20 RV: 1824 1+3 row-pairs, two Euler representations, boxes, both Laurent circles, D=10, nine angles and FP moments passed')

