"""Fast regression: measured-pair routing, signed coefficients and live analytic evaluation."""
import json
from decimal import Decimal as D
from v20cl import C,ctx,read,raw,results
from v20cl_four import read4,compile4,value4,short
ctx.prec=280
def check(prefix,table,expected):
    data=json.loads((results/(prefix+'_answer.json')).read_text(encoding='utf8'))
    assert data['records']==sum(map(len,table.values()))
    assert {tuple(map(int,e.split(','))) for e in data['shapes']}==set(table)
    assert data['powers']==list(range(-6,1))
    assert max(data['scaled'].values())<1e-15
    for angle,vals in data['values'].items():
        for color,row in vals.items():
            for i,y in enumerate(row):
                t=sum((D(s[angle][color][i])for s in data['shapes'].values()if color in s[angle]),D(0))
                assert abs(t-D(y))<D('1e-19')*(1+abs(t))
    refs=json.loads((results/(prefix+'_check.json')).read_text(encoding='utf8'))
    if isinstance(refs,dict):refs=[refs]
    for ref in refs:
        assert len(ref['rows'])==expected
        for row in ref['rows']:
            key=max((key for key in row if key.startswith('rel_')),key=lambda x:int(x[4:]))
            assert row[key]<1e-7
    print(prefix,len(table),data['records'],max(data['scaled'].values()))

T=read();U=read4()
assert len(T)==6 and len(U)==11 and not set(T)&set(U)
check('v20cl',T,15)
check('v20cl_four',U,35)
b=C('.023')
tab=compile4(U)
assert len(short(1+b,tab))==30
R=raw(b,T,['0.5'],82)
S=value4(b,tab,['0.5','C_parameter'],82)
for q,v in [(R[5,6,7,7,24,24]['0.5']['FFA'],'8726.76260580'),
            (R[3,3,12,12,28,28]['0.5']['FFF'],'51.3521863852'),
            (S[5,9,13,13,15,15]['0.5']['FFA'],'77.0433599931'),
            (S[3,5,12,13,15,15]['C_parameter']['FFA'],'-7620.66860612')]:
    assert abs(q/C(v)-1)<1e-10
print('17 complete unpinched shapes OK')
# Independent beta-weighted quadrature of the measured-two hypergeometric profile.
from scipy.special import hyp2f1,roots_jacobi
h=4.37
pair=(3,3,12,12,28,28)
Y=raw(C(str(h))-1,{pair:T[pair]},['0.5','C_parameter'],125)[pair]
nodes,weights=roots_jacobi(96,h,h-1)
shape=lambda z:hyp2f1(2*h,2*h,6*h-1,z)
weighted=6*sum(weights*shape((1+nodes)/2))*2**(-2*h)
ref=weighted/(2*.25**(h-1)*shape(.5))
for c,v in Y['0.5'].items():
    assert abs(float((Y['C_parameter'][c]/v).real)/ref-1)<1e-10
print('Independent measured-pair C check OK')
