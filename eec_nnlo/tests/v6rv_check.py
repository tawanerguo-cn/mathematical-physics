"""Quick check of the analytic collinear kernel, two projections, and all ray asymptotics."""
import sys,json,subprocess
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from v6rv_scan import project,row,rays

def main():
    subprocess.run([sys.executable,'src/v6rv_prove.py'],cwd=ROOT,check=True)
    result=json.loads((ROOT/'results/v6rv.json').read_text())
    errors=rays()
    assert errors['1e-09']<1e-8 and errors['1e-05']<5e-5
    for z in [.5,.99]:
        tab=result[str(z)]
        ct=project(z,640)
        np.testing.assert_allclose(ct,tab['CT'],rtol=2e-12,atol=5e-10)
        for a in tab['rows']:
            b=int(a['group']!='A')
            known=a['R_minus_CT']
            np.testing.assert_allclose(np.array(a['R'])-ct[b],known,atol=1e-9)
            if a['group']=='B':
                # Independent three-dimensional check against all four-dimensional runs.
                check=row(z,3,a['rule'])
                np.testing.assert_allclose(check[:3],a['R'][:3],rtol=1e-12,atol=2e-11)
        if z==.99:
            assert max(abs(np.array(tab['edges']['B'][-1]['pole_delta'])))<4.e-6
        for info in tab['sums']:
            i,j=info['row_indices']
            bulk=sum(tab['rows'][k]['bulk_finite'] for k in (i,j))
            edge=sum(tab['edges'][g][-1]['R'][3] for g in 'AB')
            np.testing.assert_allclose(bulk+edge-ct[:,3].sum(),info['fine_edge_sum'],atol=2e-10)
    print('v6rv pass: exact spin and average, 432 binary128 points, two angles, projected poles')
if __name__=='__main__':main()
