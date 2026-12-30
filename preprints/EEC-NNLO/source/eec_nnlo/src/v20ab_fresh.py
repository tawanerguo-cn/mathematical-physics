"""Evaluate an unlisted angle, independently of the nine matching rows."""
from v20ab_any import *
from v20ab_reangle import rerun,combo,ss
from v20ab_anglecheck import run as compare
from v20ab_ppadapt import run as pp
from v20ab_psangles import verify_support
def compute(z,check=True):
    if known(z) is not None:raise ValueError('Use this sample check at an angle outside the nine rows')
    if check:compare(z)
    check_order=verify_support(z)
    base=components(z)
    for stage in [1,2]:pp(z,stage)
    rerun(z,1,2e-6,1e-5)
    ss(z,5e-7)
    v=combo(z)
    v['initial']=base['FFf'];v['support']=check_order
    v['uses_nine_z_matching_rows']=False
    if z==.37:
        f=read(RES/'v20ab_point_0.37_L0_16_10.json')
        v['old_fixed_mass']=f['FFf'];v['old_base_diff']=v['other']['base']-f['base']
    (RES/f'v20ab_fresh_{label(z)}.json').write_text(json.dumps(v,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print('fresh',z,v['FFf'],v['pole_error'])
    return v
if __name__=='__main__':compute(float(sys.argv[1]) if len(sys.argv)>1 else .37)
