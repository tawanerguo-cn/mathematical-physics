"""Fast D-layer guard. Recompute the exact RR proof and check the two quadrature logs."""
from pathlib import Path
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import v5ad

def result(suffix):
    return json.loads((ROOT/'results'/('v5ad'+suffix+'.json')).read_text())

def run():
    assert json.loads(json.dumps(v5ad.proof()))==result('')
    rv=result('4')
    for ch in ('q','g'):
        assert len(rv[ch])==3
        assert max(x['scaled_error'] for x in rv[ch])<1.e-28
    assert min(abs(float(x['original'])-float(x['cdr'])) for x in rv['g'])>1.e-3
    logs=result('_limits')
    r=logs['original_EG']['5symmetric']
    assert abs(r['raw'][-1]-23/36)<5.e-6
    for spec,row in logs['corrected'].items():
        val=[v[-1] for k,v in row.items() if k!='scaled_real'][-1]
        if spec!='5S5+C34': assert abs(val)<4.e-6
    r=logs['mapped_spin_alpha_1']['S5+C34']['paired345']
    assert abs(r[-1])>7.e-4 and abs(r[-1]/r[-2]-1)<.01
    for row in logs['mapped_spin_alpha_half'].values():
        assert abs(list(row.values())[-1][-1])<4.e-6
    print('D layer: exact 5-body CDR and double-soft residues, stored 4-body and mapped limits passed.')

if __name__=='__main__':run()
