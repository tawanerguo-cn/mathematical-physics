"""v10a fast regression without Fortran builds."""
import json,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from v10a_split import run
from v10a_join import summary
def test_v10a():
    w=run()
    def read(k):
        return json.loads((ROOT/f'results/v10a{k}.json').read_text())
    for a,b in zip(w['witness'],read('_repair')):
        assert a['remaining'][0]>3e-10 and a['remaining'][1]<3.4e-10
        assert list(a['axis'])==b['w'] and abs(a['value']-b['limit'])<1e-14
        x=b['rows'][-1]['mean']
        assert abs(x[0]+x[5]-a['value'])<3e-6 and abs(x[3])<2e-6
    assert w['a40'] and w['formulas']==read('_split')['formulas']
    p=read('_peak')[0]
    assert abs(p['verified']-p['value'])<1e-10 and abs(p['value'])<.01*abs(p['before'])
    assert read('_shift')['masks']['error']<1e-11
    mirror=read('_check')
    assert len(mirror)==12 and {(r['id'],r['key']) for r in mirror}=={(i,k) for i in range(6) for k in ['m','n']}
    assert max(r['mirror'] for r in mirror)<1e-11
    assert all(r['active']==r['veto']==45 for r in mirror)
    s=summary()
    assert abs(s['mixed']-read('')['mixed'])<1e-8 and s['count']==120*65536
    print('v10a OK')
if __name__=='__main__':test_v10a()
