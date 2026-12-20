"""Deterministic pieces in the hard-first representation. Only raw mask 15 remains."""
import numpy as np
from v20np5fa_global import order
from v20np5fa_kernels import load,save

def run():
    data={}
    tri=load('tricap_2')['levels'][-1]['angles']
    old=load('reduced')['points']
    inspect=load('capcheck')['points']
    for z in (.25,.5,.75):
        key=str(z)
        sub=load('global_'+key)
        g=old[key]
        row={'triple':tri[key],'pairs':[]}
        for n in (12,18):
            p=order(z,n,pair=True)
            row['pairs'].append(dict(n=n,direct=float(p[:,0].sum()),ordering=float(p[:,1].sum()),
                  total=float(p.sum()),parts=p.tolist()))
        r1,r2=row['pairs']
        row['pair_absolute_change']=float(abs(np.array(r1['parts'])-np.array(r2['parts'])).sum())
        y=g['subtotal']+tri[key]['total']+r2['total']
        f=np.array(g['masks'])[:,0]
        row['all_except_15']=y
        row['K15_from_older_LC']=g['original']-y
        row['K15_new_samples']=float(f.mean())
        row['K15_new_SE']=float(f.std(ddof=1)/np.sqrt(len(f)))
        row['LC_new_check']=float(y+f.mean())
        row['diff_new_minus_original']=float(y+f.mean()-g['original'])
        t=tri[key]
        u=inspect[key]
        expected=np.array([r2['total'],t['total'],t['total']-t['shift'],t['shift']])
        row['capcheck_samples_minus_projection']=(np.array(u['mean'])-expected).tolist()
        row['capcheck_sampling_se']=u['sampling_se']
        data[key]=row
        print(z,r2['total'],row['pair_absolute_change'],y,
              row['K15_from_older_LC'],row['K15_new_samples'],row['K15_new_SE'],flush=True)
    save('finish',dict(points=data,scope='Harder-leg-first decomposition, retaining the measured energies only in the observable. All pieces but the unshifted, four-axis difference are evaluated deterministically.',
       warning='New small samples are for independent checks only. Grid shifts and tail risks are excluded from any sampling errors. The production LC tables are unchanged.'))
if __name__=='__main__':run()
