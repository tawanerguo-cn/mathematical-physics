"""Open-angle pilot and independent checks of the three re-aligned pair faces."""
from v20np5 import *
import argparse

TRAIN=tuple(128291+331*i for i in range(8))
TRAIN_POWERS=(1.45,3.5,2.6,1.9,1.2)
TEST=(218507,220747,229961,231151,241991,249589,255007,257687)
ALTERNATE=(360779,367957,370261,379309,388169,398431,403079,413443)
CONTROL=np.array([16.,21.,14.5])

def block(seed,n,orientation,powers):
    x=qmc.Sobol(5,seed=seed).random_base2(n)
    a=unit(.5,x,orient=orientation,powers=powers).sum(1)
    c=a[:,:,1]+CONTROL*a[:,:,0]
    # Verify the peaks and the first few nodes nearest the critical axes.
    indices=np.unique(np.r_[np.argsort(abs(c),axis=0)[-4:].ravel(),
                           np.argsort(np.minimum(x,1-x),axis=0)[:3].ravel()])
    w=unit(.5,x[indices],orient=orientation,powers=powers,wide=True).sum(1)
    delta=(w-a[indices])
    wide=float(np.max(abs(delta[:,:,1]+CONTROL*delta[:,:,0]))/len(a))
    assert wide<.01,(seed,wide)
    return dict(seed=seed,n=n,orientation=orientation,powers=powers,rows=a.mean(0).tolist(),
                half=a[:len(a)//2].mean(0).tolist(),peak=(abs(c).max(0)/len(a)).tolist(),
                checked=len(indices),peak_change=wide)

def summary(reps,field):
    ref,shift=reference()
    y=np.array([r[field] for r in reps])
    raw=y[:,:,1]
    val=raw+CONTROL*(y[:,:,0]-ref[:,0])
    stat=lambda x:dict(mean=x.mean(0).tolist(),sd=x.std(0,ddof=1).tolist(),
                       se=(x.std(0,ddof=1)/len(x)**.5).tolist())
    return dict(rows=stat(y),ref=ref.tolist(),zscore=((y[:,:,[0,2,3]].mean(0)-ref)*len(y)**.5/
                    y[:,:,[0,2,3]].std(0,ddof=1)).tolist(),
                control=CONTROL.tolist(),controlled=stat(val),
                shift=shift.tolist(),H5_minus_B=stat(val+shift))
def run(tag):
    seeds,n,powers={'pilot':(TRAIN,13,TRAIN_POWERS),'test':(TEST,15,POWERS),
                    'alternate':(ALTERNATE,14,(1.4,3.6,2.4,2.,1.3))}[tag]
    path=root/f'results/v20np5_{tag}.json'
    d=dict(scope='Nonflavour Qpair z=0.5 only. H5_minus_B requires a separate B. Scramble spread ignores reference errors.',
           colors=['FFF','FFA','FAA'],columns=['pole','finite','2J0','2J1'],replicas=[])
    if path.exists():d=read('v20np5_'+tag)
    for i,seed in enumerate(seeds):
        if i<len(d['replicas']):
            item=d['replicas'][i]
            assert item['seed']==seed and list(powers)==item['powers'] and item['n']==n
            continue
        r=block(seed,n,i%2,powers)
        d['replicas'].append(r)
        print(tag,i,r['peak'],r['peak_change'],flush=True)
        path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    d.update(full=summary(d['replicas'],'rows'),prefix=summary(d['replicas'],'half'))
    path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print(tag,d['full']['controlled'],d['full']['zscore'],flush=True)
    return d
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('groups',nargs='*')
    args=parser.parse_args()
    for tag in args.groups or ['pilot','test','alternate']:run(tag)
