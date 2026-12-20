"""Regression for the exact C-layer records and first-moment archive."""
from pathlib import Path
import sys,json,gzip
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from v5c_summary import LOG,summarize
def data(name):
    return json.loads((ROOT/'results'/('v5c'+name+'.json')).read_text())
def check():
    assert data('_identity')['zero'] and data('_identity')['progress'][-1][1:]==[0,0]
    if '--proof' in sys.argv:
        from v5c_identity import difference,certify
        assert certify(difference())['zero']
    for x in data('4'):
        for k in ('qB','qC'):
            assert x[k]['scaled_error']<1.e-28 and x[k+'_inferred_scale']==.5
    paths=data('_limits')['paths']
    assert len(paths)==63 and paths['4S1']['original_q_scaled'][-1]>1
    for rec in paths.values():
        for k in ('q','g'):
            assert abs(rec[k][-1])<(1.e-5 if rec[k+'_relative'] else 3.e-4)
    raw=json.loads(gzip.decompress(LOG.read_bytes()))
    s=summarize(raw)
    for t in s['checks']:
        v=s['checks'][t]['volume']
        assert abs(v['value']-(1/12 if t.startswith('rv') else 1/144))<5*v['se']
    for x,y in zip(s['scan'],data('_summary')['scan']):
        assert abs(x['FFF_I0']-y['FFF_I0'])<1.e-10
        assert abs(x['SU3_Cpar']-x['FFF_I0']/9)<1.e-11
    print('C layer: hard kernels, 63 unresolved paths and archived moments passed')
if __name__=='__main__':check()
