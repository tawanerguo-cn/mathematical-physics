"""Rebuild the direct-minus-projection offsets and check Laurent signs and UV bookkeeping."""
from v20vvrest import offset,data,RES,read,numeric,COLORS,POWERS,fmt,FILE
from v20hardpole import matrices
from mpmath import mp
import numpy as np
from hashlib import sha256
from collections import defaultdict
import json

def maximum(x):return max(abs(i)for i in np.asarray(x,dtype=object).flat)
def gap(x,y):
    assert x.shape==y.shape
    return maximum((x-y)/(1+abs(y)))
def array(x):return np.asarray([mp.mpf(str(i))for i in x],dtype=object)

def check(z):
    p=offset(z,digits=27)
    R,D,U=[p[k]for k in ('RR_offset','RV_offset','UV')]
    ref=data('v20hardpole',z)['cuts']
    hard=array(data('v20hard',z)['total'])
    vv=numeric(data('v20vv',z)['total']).T
    g=numeric(data('v20fourw',z)['g1W'])
    direct=numeric(data('v20hardpole_rv',z)['value'])
    d12=numeric(data('v12angles',z)['rv_plus_insertion'])*np.array([1,-1,1,-1])
    grid=numeric(data('v20four',z)['raw'])
    G,C,V=matrices(grid[:6],grid[6:],True)
    alt=-G-C-V
    alt[:6]+=d12
    alt0=offset(z,projected=p,W=grid[:6],B4=grid[6:,:4])
    ff=data('v20hardff_raw',z)
    calibrated=D[5].copy()
    calibrated[4]+=mp.mpf(ff['H4'])
    Fff_raw=numeric(ff['bare_RV']).sum(axis=0)
    ledger=array(data('v4ledger',z)['RV_blocks']['Fff'])*np.array([1,-1,1,-1,1])
    diagnostics={
        'shared_poles':max(gap(cand[:,:4],numeric(ref[k]))for k,cand in zip(('RR','RV','UV'),(R,D,U))),
        'shared_H3':gap((R+D+U+vv)[:,4],hard),
        'shared_all_poles_abs':maximum((R+D+U+vv)[:,:4]),
        'shared_UV':gap(U[:6,1:],numeric(data('v20four_uv',z)['UV'])),
        'shared_g1W':gap(p['g1W'][[0,1,2,3,4,6]],g),
        'direct_nlo_bare_top3':gap(D[:,:3],direct),
        'old_projection_other_four_grid_pole1':gap(D[:,3],alt[:,3]),
        'shared_3body_other_four_grid_offset0':gap(D[:,4],alt0['RV_offset'][:,4]),
        'Fff_raw_different_integrand':gap(calibrated[2:],Fff_raw),
        'Fff_v4ledger':gap(calibrated,ledger)}
    assert not any(R[5])and not any(D[5,:2])and not any(D[6,:3])
    assert maximum(D[:,4]-p['rv3'][:,4]+p['I4'][:,4]+U[:,4])<mp.mpf('1e-27')
    return dict(values={k:fmt(v,35)for k,v in p.items()},
      Fff_BareRV=fmt(calibrated,32),RV_offset0_other_4D_minus_GPL=fmt(alt0['RV_offset'][:,4]-D[:,4],9),
      diagnostics={k:fmt(v,10)for k,v in diagnostics.items()}),diagnostics
def run():
    mp.dps=52
    worst=defaultdict(lambda:mp.zero)
    checks={}
    for z in read('v20fourw')['points']:
        checks[z],d=check(z)
        for k,v in d.items():worst[k]=max(worst[k],v)
        print(z,checks[z]['values']['RV_offset'][0][-1],flush=True)
    diag={k:fmt(v,10)for k,v in worst.items()}
    print(diag,flush=True)
    assert max(worst[k] for k in ('shared_poles','shared_H3','shared_all_poles_abs','shared_UV','shared_g1W'))<mp.mpf('1.e-13')
    assert worst['direct_nlo_bare_top3']<mp.mpf('2.e-9')
    assert worst['old_projection_other_four_grid_pole1']<mp.mpf('5.e-4')
    assert worst['Fff_raw_different_integrand']<mp.mpf('1.e-5')
    files=[FILE.name]+[k+'.json'for k in ('v20fourw','v20four_uv','v20hardff_raw','v20hardpole',
        'v20hardpole_rv','v12angles','v4ledger','v20hard','v20vv','v20four')]
    out=dict(scope='CDR, Born, open dz, b=-eps. Add H4 only to the last RV_offset column. Add H5 only to last RR_offset column. The singlet split here is H4=box+F, H5=R_P+G_P.',
        precision='Reproduction digits. W and B4 series do not have rigorous propagation bounds. Ratios max abs(test-ref)/(1+abs(ref)) except _abs.',
        colors=COLORS,powers=POWERS,maximum=diag,sha256={k:sha256((RES/k).read_bytes()).hexdigest()for k in files},points=checks)
    (RES/'v20vvrest_offsets.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
