"""Compare integer-weight selective and full quadruple precision for the five-leg orbit sum."""
import json
from v20np5_bulk import event,quality,root,folder,check_weights
import numpy as np

def run():
    file=root/'build/v20ang/exact.h'
    if not file.exists():file=folder/'exact.h'
    out=dict(weights_checked=check_weights(file),detector_pair=[1,2],
             scope='Before outer integration. Event geometry and all faces are long double. No all-cube guarantee.',
             cases=[])
    for j,v in [(0,.1),(0,1.e-7),(1,.1),(1,1.e-3),(1,1.e-5),(1,1.e-7),(2,.1),(2,1.e-7)]:
        row=[1.,.84,.77,.33,.26,v,v,1.1,2.5,.46]
        ref=event(j,row,which=4,ext=1)[0]
        guarded=event(j,row,which=4,ext=3)[0];stat=quality()
        full=event(j,row,which=4,ext=4)[0]
        err=float(abs(guarded-full).max())
        assert np.isfinite(err) and err<1.e-8
        out['cases'].append(dict(chart=j,row=row,extended=ref[4].tolist(),guarded=guarded[4].tolist(),
                                 all=full[4].tolist(),delta=err,quality=stat))
        print(j,v,err,stat['promoted'],stat['orbits'],flush=True)
    (root/'results/v20np5_guard.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()
