"""Regression of all three color rows and angular kernels of RR 367."""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from decimal import Decimal as D
import json
root=Path(__file__).resolve().parents[1]
def read(tag):return json.loads((root/'results'/f'{tag}.json').read_text(encoding='utf8'))
def test_sources():
    from v20input import getlines
    e,rows=next(row for i,row in enumerate(getlines('RR'))if i==367)
    assert e==[5,7,12,14,15,15] and len(rows)==2172
    tab={(c,n,p):Q(a,b)for c,n,p,a,b in rows}
    assert len(tab)==len(rows)
    assert all(q==tab[0,n,p]*(1,Q(-3,2),Q(1,2))[c]for (c,n,p),q in tab.items())
    out=read('v20recoil367')
    assert out['ids']==[367]and out['records']==2172 and out['masks']==[e]
    assert len(out['reductions'])==8
    for name,digest in out['reductions'].items():
        assert sha256((root/'results'/name).read_bytes()).hexdigest()==digest
def test_table():
    d=read('v20recoil367')
    assert d['b']=='-epsilon'and d['powers']==list(range(-6,1))
    key='5,7,12,14,15,15'
    assert d['shapes'][key]==d['values']
    assert d['scaled_shift'][key]<1.e-10
    hi=d['values']['0.5'];lo=d['lower']['0.5']
    assert set(hi)==set(lo)=={'FFF','FFA','FAA'}
    for c,q in zip(('FFF','FFA','FAA'),(1,D('-1.5'),D('.5'))):
        assert len(hi[c])==7
        assert max(abs(D(x))for x in hi[c][:3])<D('1e-10')
        assert max(abs(D(x)-D(y))/(1+abs(D(y)))for x,y in zip(lo[c],hi[c]))<D('1e-10')
        assert max(abs(D(x)-q*D(y))for x,y in zip(hi[c],hi['FFF']))<D('1e-18')
    M=d['M1_checks_b043']
    assert len(M)==2 and max(M[-1]['M1_relative'].values())<1e-12
    for c in hi:
        a=D(M[-1]['direct'][c])
        b=D(M[-1]['measured'][c])
        assert abs(b/a-1)<D('1e-12')
def test_angles():
    check=read('v20recoil367_check')
    row=[u for u in check['checks']if u['N']==112]
    assert len(row)==12
    assert max(t['relative']for t in row)<1e-8
if __name__=='__main__':
    test_sources()
    test_table()
    test_angles()
    print('RR 367 source, archive and angular checks passed.')
