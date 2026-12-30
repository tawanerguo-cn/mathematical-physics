"""Assemble the four-body tables; all physical inputs for the numerical
cross-checks are retained separately from the raw four-body integrals."""
from copy import deepcopy
import json
import numpy as np
from v20four import root,names,combine
from v20four_grid import points

def data(key):
    return json.loads((root/'results'/f'{key}.json').read_text(encoding='utf-8'))
def change(x,y):
    a,b=np.array(x),np.array(y)
    return float(np.max(abs(a-b)/(1+abs(b))))
def run(dense=True):
    series={k:points('v20four_'+k) for k in (['initial','beta','rational']+(['dense'] if dense else []))}
    selected={}
    # Selection is by angle to resolve the changing azimuth scale.
    for z in sorted(series['initial']):
        k='rational' if z>=.9 else 'beta' if z>=.5 else 'initial'
        obj=deepcopy(series[k][z])
        obj['az']={'rational':-1,'beta':2,'initial':0}[k]
        if dense and z in series['dense']:
            first=obj
            obj=deepcopy(series['dense'][z])
            obj['coarse']={a:b for a,b in first.items() if a!='coarse'}
            obj['scaled_change']=change(first['regular'],obj['regular'])
        selected[f'{z:.2f}']=obj
    out=dict(scope='Born CDR. raw = W followed by B4. regular = b^2 (S-O-P), b=-epsilon. These are four-body integrals, not the complete RR below the double pole.',
             names=names,raw_powers=list(range(-2,3)),regular_powers=[0,1,2],points=selected)
    for key in ('high_scaled','double_scaled','singlet_pole_scaled','nlo_scaled','previous_scaled','scaled_change'):
        out['max_'+key]=max(v[key] for v in selected.values())
    print({k:v for k,v in out.items() if k.startswith('max_')})
    (root/'results/v20four.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':
    import sys
    run('--without-dense' not in sys.argv)
