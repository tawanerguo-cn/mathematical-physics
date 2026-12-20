"""Combine only pieces with disjoint definitions in the untransported angular chart scheme."""
from v20angcv import root,read,w,json,np
from v20angtri import exact
def run():
    t=read('v20angtri_check')
    hi=read('v20angpoints')['points'];flag=read('v19extend')['points']
    out={}
    for k,v in t['points'].items():
        triple=np.array(v['values'])
        hard=np.array(hi[k]['integrated'])
        jets=np.array(flag[k]['values'],float)
        # In this convention all other simple poles are the remaining pair faces.
        pair=np.array(hi[k]['less_flags_pole_nlo'])-triple[:,0]
        known=jets[:,2]+triple[:,1]-hard[:,2]
        out[k]=dict(triple=triple.tolist(),pair_pole_by_difference=pair.tolist(),
              known_residual_shift=known.tolist(),SU3=dict(triple=(w@triple).tolist(),
             pair_pole_by_difference=w@pair,known_residual_shift=w@known))
    return dict(scope='Common angle charts before angle transport. Complete R5 needs the finite pair face and 4D double difference in addition to known_residual_shift.',colors=['FFF','FFA','FAA','FFf','FAf'],points=out)
if __name__=='__main__':
    out=run()
    for k in ['C','0.50']:print(k,out['points'][k]['SU3'])
    (root/'results/v20angtri_assemble.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
