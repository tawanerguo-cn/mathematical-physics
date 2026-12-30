"""Independent read-back of the two case-sensitive color keys and interval errors."""
from v20rfseven_guard import install
install(930)
from flint import arb,ctx
from pathlib import Path
import json
import math
import sympy as sp
from v20nineflseries import predict
from v20nineflavor import angles

res=Path(__file__).resolve().parents[1]/'results'
def read(stem):
    return json.loads((res/(stem+'.json')).read_text(encoding='utf8'))
def run():
    a=read('v20nine_flavor')
    old=read('v20ab_nine');matched=read('v20hardff_raw')['points']
    assert tuple(t['z']for t in a['Fff'])==tuple(t['z']for t in a['FFf'])==angles
    for v,x,y in zip(old,a['FFf'],a['Fff']):
        assert v['z']==x['z']==y['z']and x['total']==v['FFf']and x['total']!=y['total']
        assert math.isclose(x['abs_delta'],abs(v['difference']),abs_tol=1e-12)
        assert x['max_abs_pole_error']==max(map(abs,v['pole_error']))
        with ctx.workdps(135):
            B=arb(y['ball'])
            assert B.overlaps(arb(y['low_ball'])) and B.rad()<arb('1e-48')
            assert abs(B-arb(y['total']))<=arb(y['abs_error_bound'])
            assert abs(B-arb(y['decimal']))<=arb(y['abs_decimal_error_bound'])
            z=str(y['z'])
            assert abs(B-arb(matched[z]['total']))<arb('1e-31')
    t=read('v20nineflseries')
    assert len(t['rows'])==34
    for row in t['rows']:
        _,P,Q,C,poles=predict(row['n'])
        assert not sp.expand(C-sp.sympify(row['log2']))
        assert all(not sp.expand(k-sp.sympify(u))for k,u in zip(poles,row['implied_poles_123']))
        assert not sp.expand(sp.sympify(row['source_projection'])-C-poles[1]/2)
    print('9 FFf chart sums, 9 Fff enclosures and 34 z powers OK')
if __name__=='__main__':run()

