"""Verify the additional top-remainder projection, excluding the other contractions."""
from v20jric_rend import *
from decimal import Decimal
def read(suffix):return json.loads((results/('v20jric_rpole_'+suffix+'.json')).read_text(encoding='utf8'))
def test():
    K=read('K1')
    assert len(K)==7 and all(len(V)==1296 for V in K)
    old=json.loads(kernel_path(1).read_text(encoding='utf8'))
    assert all(u[::2]==v for u,v in zip(K,old))
    # H-1 vanishes at t=0, but has a log(1-t) branch at t=1.
    odd=K[0][1::2]
    assert all(x=='0'for x in odd[:216]+odd[432:])
    assert any(x!='0'for x in odd[216:432])
    assert read('weight1')['valuation']==1 and read('weight2')['valuation']==2
    checks=read('check')
    assert len(checks['primitive'])==len(checks['chart'])==4
    assert len(checks['quadrature'])==6
    assert max(Decimal(z[-1])for z in checks['quadrature'])<Decimal('1e-48')
    coeff=read('cut1')
    assert set(coeff)=={str(i)for i in range(-6,2)}
    assert not any(s.sympify(t).free_symbols for t in coeff.values())
    print('OK: i1 additional FFF-2FAA contribution, 4536 old endpoint components verified, rational and integral checks.')
if __name__=='__main__':test()
