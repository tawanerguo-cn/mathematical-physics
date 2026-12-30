"""Independent all-angle C-parameter moment of the four-body cut."""
from v20four import root,three,moment,combine,names
import time,json,sys
import numpy as np

def run(orders,charts=32):
    out=dict(scope='C weight 6 z (1-z). The regular coefficients omit the outer b^-2.',
             names=names,raw_powers=list(range(-2,3)),regular_powers=[0,1,2],points={})
    ref=json.loads((root/'results/v17check_moment.json').read_text(encoding='utf-8'))
    d,o,c,j=three('C')
    start=time.monotonic()
    for n in orders:
        vol,B=moment(n,charts=charts)
        val=combine(B,o,c)
        double=val[:5,2]+d[:,2]+c[:,2]+j[:,2]
        diff=double-np.array(ref['fine'][:5])
        a=dict(order=n,volume=vol,volume_error=vol-1/12,raw=B.tolist(),regular=val[:,2:].tolist(),
               high=val[:,:2].tolist(),double=double.tolist(),double_difference=diff.tolist(),
               exchange_difference=B[9,2]+2*ref['exchange'][-1])
        if out['points']:
            last=list(out['points'].values())[-1]
            a['scaled_change']=float(np.max(np.abs(np.array(last['regular'])-val[:,2:])/(1+np.abs(val[:,2:]))))
        out['points'][str(n)]=a
        print(n,round(time.monotonic()-start,2),vol-1/12,diff,np.max(abs(val[:,:2])),a['exchange_difference'],a.get('scaled_change'),flush=True)
        file='v20four_cm32.json' if charts==32 else 'v20four_cm.json'
        (root/'results'/file).write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':
    args=sys.argv[1:]
    run([int(t)for t in args if t!='--legacy26'] or [8,11,14],26 if '--legacy26' in args else 32)
