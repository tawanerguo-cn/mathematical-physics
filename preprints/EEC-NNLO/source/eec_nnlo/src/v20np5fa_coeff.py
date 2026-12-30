"""Open-angle deterministic part of H5_diag in the hard-first convention."""
import numpy as np
from mpmath import mp
from v20np5fa_kernels import load,save,res
from v20np5fa_global import angular,order,scale12_14
from v20np5fa_compact import collect
from v20np5fa_endpoint import closed,weights
from v20np5fa_tricap import born

def exists(label):
    return (res/('v20np5fa_'+label+'.json')).is_file()

def provide(z,nface,ncounter,m,az):
    """Generate only missing four-particle grids, using archived universal shapes."""
    from v20np5fa_faces import coefficients
    from v20np5fa_four import run as four
    from v20np5fa_counter import run as ct
    from v20np5fa_pair import run as pair
    if not exists('mobfaces_'+str(z)):coefficients(z,True)
    suffix='%s_%d_%d_%d'%(z,ncounter,m,az)
    if not exists('counter_'+suffix):
        if not exists('four_'+suffix):four(z,ncounter,m,az)
        ct(z,ncounter,m,az)
    if not exists('pair_%s_%d_%d_%d_4'%(z,nface,m,az)):pair(z,nface,m,az,4,counter_level=ncounter)

def partial(z,n=16,npair=12,nface=30,ncounter=32,m=3,az=1,*,generate=False):
    """The missing term is exactly the raw mask 15, without either cap.
    Return diagnostics for one set of grid levels, not an uncertainty bound.
    """
    z=float(z)
    if not 0<z<1:raise ValueError('open angle required')
    if generate:provide(z,nface,ncounter,m,az)
    G=angular(z,nface,4,ncounter,m,az)
    a,b=scale12_14(z)
    s=order(z,n).sum(0)
    e=order(z,n,edge=True)
    p=order(z,npair,pair=True).sum(0)
    with mp.workdps(60):
        delta=float(closed(z)['single_constant']-sum(weights(row['kind'])*x for row,x in zip(collect(),e)))
    v=load('tricap_2')['levels'][-1]
    t=born(z,v['q'],v['g'])
    r=G.copy()
    r[-2:]+=s+a+b
    r[-1]+=p.sum()+t['total']
    return dict(z=z,scope='H5_diag only, omitting raw mask 15. No exchange term.',
        warning='Single grid evaluation. Check pole residuals and vary grid levels before use.',
        levels=dict(single=n,pair=npair,face=nface,counter=ncounter,m=m,az=az,shape=v['n']),
        angle_and_counter=G.tolist(),K12=a.tolist(),K14_adjacent=b.tolist(),
        single=s.tolist(),triple_cap=t,pair_cap=p.tolist(),poles=r[:-1].tolist(),
        before_endpoint_replacement=float(r[-1]),endpoint_correction=delta,
        all_except_raw15=float(r[-1])+delta)
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        z,*cfg=arg.split(',')
        x=partial(float(z),*map(int,cfg),generate=True)
        print(z,x['poles'],x['all_except_raw15'],flush=True)
        save('partial_%s_%s'%(z,'_'.join(cfg)or 'default'),x)
