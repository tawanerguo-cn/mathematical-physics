"""Check the exact partition, angular projections, numerical circles and raw comparisons."""
import json
from decimal import Decimal
from v20rec import results,components,groups,getlines,colors
from v20rec_kernel import C,ctx,angles,load,raw
from v20rec_triple import triple_raw
from v20rec_two_kernel import two_raw
from v20rec_check import outer,setup,direct_internal
import numpy as np

def report(name):
    return json.loads((results/f'v20rec_{name}.json').read_text(encoding='utf-8'))

def test_partition():
    allowed={3,5,12,13,20,21,24,28,29,30}
    all28={i:(e,T) for i,(e,T) in enumerate(getlines('RR')) if 28 in e and len(components(e))==1}
    got=report('answer')
    ids={i for i,(e,_) in all28.items() if set(e)<=allowed}
    assert len(all28)==97 and len(ids)==25
    assert ids==set(got['indices']) and sum(len(all28[i][1])for i in ids)==got['records']==35593
    assert not ids.intersection(groups['already_in_v18'])
    entries=[]
    for name in groups:
        d=report(name)
        assert set(d['indices'])==set(groups[name])
        assert set(d['values'])==set(angles)
        assert d['powers']==list(range(-6,1))
        assert max(d['scaled_by_family'].values())<1.e-12
        assert d['additive']==(name!='already_in_v18')
        if d['additive']:entries.append(d)
    for s,row in got['values'].items():
        assert set(row)==set(colors[:5])
        for c,val in row.items():
            for k,v in enumerate(val):
                total=sum(Decimal(e['values'][s][c][k])for e in entries if c in e['values'][s])
                assert abs(total-Decimal(v))<Decimal('1e-21')

def test_projection():
    ctx.prec=250
    for name in groups:
        method=two_raw if name=='two' else triple_raw if name in ('mixed13','joint')else raw
        b=C('3.37')-1 if name!='two' else C('4.37')-1
        data=method(b,load(name),146,['0.5','C_parameter'])
        assert all(v.is_finite() for row in data.values() for v in row.values())
        # Check that a lower truncation gives the same convergent-region angular value.
        alt=method(b,load(name),114,['0.5'])
        for k,v in data['0.5'].items():
            assert float(abs(alt['0.5'][k]/v-1))<3e-8,(name,k)
    baseline=report('check')
    assert max(x['64']for x in baseline['max_relative'].values())<1.e-10
    for name in ('check13','check_joint','check_two'):
        rr=report(name)
        assert max(max(x['64'].values())for x in rr['max_relative'].values())<1.e-9
    assert report('check_two')['angular']['128']<1.e-10
    assert max(x['17']for x in report('raw_two')['max_relative'].values())<1.e-8

def test_raw_one():
    from v20rec import read
    ctx.prec=224
    h=3.37
    e,T=read([112])[112]
    p=setup(e,T,h)
    Z=np.linspace(.05,.95,5)
    values=[direct_internal(h,z,.5,p) for z in Z]
    coeffs={k:np.polynomial.polynomial.polyfit(Z,[s[k] for s in values],4) for k in values[0]}
    answer=raw(C('2.37'),load('mixed5'),95,['0.5'])
    direct=outer(h,.5,28,coeffs)
    for c,x in direct.items():
        assert abs(x/float(answer['0.5'][112,c].real.mid())-1)<1.e-10

if __name__=='__main__':
    test_partition()
    test_projection()
    test_raw_one()
    print('v20rec: 25 connected masks and independent checks passed')
