"""Run with PYTHONPATH=build/lib:src from project root."""
from v18joint_exact import test as exact
from v18joint_check import quad,mp,root,json
import numpy as np
def data(k):
    return json.loads((root/f'results/v18joint{k}.json').read_text())
def test_joint():
    mp.dps=32
    assert exact()==data('_exact')
    assert quad(40,4)['scaled']<1e-7
    for p in data('')['points'].values():
        assert p['direct_scaled']<1e-9
        assert np.allclose(np.array(p['transfer'])[:,0]/p['born'], [0,2,1,0,0])
        assert np.allclose(np.array(p['plain_joint'])+p['transfer'], p['mapped_joint'])
    assert max(t['sub'] for t in data('_local')['rows'][1::2])<.0002
    for t in data('_wall')['rows'][2::3]:
        assert t['sub']<.002
        assert (np.max(np.abs(t['full'][3]))==0)==(t['lam']<1)
if __name__=='__main__':
    test_joint()
    print("v18joint PASS")
