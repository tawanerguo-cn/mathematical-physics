"""Cross-check the analytic angular reductions without changing the production estimator."""
import numpy as np
from v20np5fa_kernels import load,save,res

def run():
    ans={}
    master=load('summary')
    for z,seed in [(.25,86510),(.5,86410),(.75,86610)]:
        p=load('global_'+str(z))
        row=p['levels'][-1]
        a=[load('k15cap_%s_11_%d'%(z,j))for j in range(seed,seed+5)]
        vals=np.array([u['masks15_11_7']for u in a])
        # Keep the original mask-15-only pilot as a redundant check if present.
        for k,j in enumerate(range(seed,seed+5)):
            name='k15_%s_11_%d'%(z,j)
            if (res/('v20np5fa_'+name+'.json')).exists():
                assert abs(vals[k,0]-load(name)['total'])<1e-7
        tails=vals.sum(1)
        assert np.max(abs(tails-[i['total']for i in a]))<1e-7
        check=row['subtotal'][1]+tails
        mean=float(check.mean())
        error=float(check.std(ddof=1)/np.sqrt(len(check)))
        original=master[str(z)]
        drift=np.array(row['parts'])-np.array(p['levels'][-2]['parts'])
        ans[str(z)]=dict(seed=seed,count=len(a),log2_block=11,grid=row['level'],
              K12=p['K12'],single=row['single'],K14_adjacent=p['K14_adjacent'],
              single_absolute_grid_changes=abs(drift).sum(0).tolist(),
              pole_residual=row['residual'],subtotal=row['subtotal'][1],
              mask_order=[15,11,7],masks=vals.tolist(),mean_masks=vals.mean(0).tolist(),
              covariance_of_mean=(np.cov(vals.T)/len(a)).tolist(),
              all_finite_differences=float(tails.mean()),LC=mean,LC_sampling_se=error,
              original=original['LC_H5'],original_sampling_se=original['LC_se'],
              difference=mean-original['LC_H5'])
        print(z,'masks',vals.mean(0),'LC',mean,'se',error,'shift',mean-original['LC_H5'],'drift',abs(drift).sum(0))
    save('reduced',dict(scope='Independent cross-check in the harder-leg-first coordinates, not a new production run.',
        warning='Only the last three finite masks have sampling errors. Grid differences and tails are separate. All production values are unchanged.',
        points=ans))
if __name__=='__main__':run()
