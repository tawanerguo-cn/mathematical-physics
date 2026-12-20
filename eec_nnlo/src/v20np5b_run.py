"""Half-angle FAA double subtraction with analytic reference transport."""
import argparse,json
import numpy as np
from scipy.stats import qmc
from v20np5 import reference, read, root
from v20np5b import point,pivot,fresh,folder,radii
columns=('B0','B1','pair_change','triple_change','pair_zero','triple_zero','pair_pole',
         '2tri_pole','2J0','B_direct','B_taper','B_taper_no_input')
def refs(z=.5):
    d=read('v20angtri_assemble')['points']
    k=next(k for k in d if k!='C' and float(k)==float(z))
    a=reference(z)[0]
    return np.array([a[2,0],2*d[k]['triple'][2][0],a[2,1]])

def terms(x,y,dt,du,ref):
    T=x[:,8];U=x[:,9];J=x[:,-1];A,B,C,D=y[:,:12].reshape(-1,4,3).sum(2).T
    # dt, du are inverse dlog(t), dlog(u) factors from the cube.
    P=J*(B-D*(T<1))*du
    L=J*(C-D*(U<1))*dt
    F=J*D*dt*du
    m=(x[:,0]==0)
    change=(y[:,17:19]*du[:,None]+y[:,19:21]*dt[:,None]*m[:,None])*J[:,None]
    triple=y[:,19:21]*(dt*J*(~m))[:,None]
    corr=change[:,0]+triple[:,0]
    s=J*y[:,12]
    # Evaluate the change with respect to the hard step using long-double
    # subtraction for B0 in the C++ kernel, retaining correlated roundoff.
    b=s+J*((U<1)*U*B+(T<1)*T*C-((U<1)&(T<1))*(U+T-U*T)*D)
    return np.c_[s,b,change[:,0],triple[:,0],change[:,1],triple[:,1],P+m*L,(~m)*L,F,
                 s+corr,b+corr-ref.sum(),b+corr-P-L-F]
def sample(nodes,orientation,powers,spread,mode,spin,tol,z=.5,ref=None,profile=0):
    x=pivot(nodes,powers=powers,orientation=orientation,options=fresh,spread=spread,profile=profile)
    y=point(x,z=z,full=True,spin=spin,tol=tol,mode=mode,power=0)
    if ref is None:ref=refs(z)
    _,inv=radii(nodes[:,3:5],x[:,12],powers,profile)
    q=terms(x,y,inv[:,0],inv[:,1],ref)
    if not np.isfinite(q).all():raise ArithmeticError('non-finite estimator')
    return q,x,y
def report(seed,bits,orientation,powers,spread,mode,spin,tol,z=.5,profile=0):
    u=qmc.Sobol(8,scramble=True,seed=seed,bits=48).random_base2(bits)
    v,x,y=sample(u,orientation,powers,spread,mode,spin,tol,z,profile=profile)
    n=len(u);peak=int(np.argmax(abs(v[:,10])))
    err=x[:,-1]*y[:,13]
    folder.mkdir(exist_ok=True,parents=True)
    np.savez(folder/f'run_{seed}_{profile}.npz',u=u,v=v,x=x,y=y)
    return dict(seed=seed,bits=bits,orientation=orientation,powers=powers,spread=spread,
                mode=mode,spin=spin,tol=tol,profile=profile,z=z,mean=v.mean(0).tolist(),prefix=v[:n//2].mean(0).tolist(),
                sd_points=v.std(0).tolist(),max_per_rep=(abs(v).max(0)/n).tolist(),peak=peak,
                peak_x=x[peak].tolist(),peak_value=v[peak,10]/n,
                mean_error=err.mean(),max_error_per_rep=err.max()/n,restore=y[:,15:17].sum(0).tolist())
def summarize(reps,key):
    v=np.array([r[key] for r in reps])
    mean=v.mean(0);sd=v.std(0,ddof=1)
    return dict(mean=mean.tolist(),sd=sd.tolist(),se=(sd/np.sqrt(len(v))).tolist())
def run(tag):
    cfg={'pilot':(8,11,705593,(1.5,1.5,1.6,1.6,1.9),1.2,3,3,.05,0),
         'radial':(4,11,705593,(1.5,1.5,1.3,1.3,1.9),1.2,3,3,.05,.7),
         'test':(8,12,813967,(1.45,1.45,1.3,1.3,1.8),1.2,3,3,.05,.7),
         'cross':(8,12,928279,(1.35,1.35,1.4,1.4,1.95),1.,4,3,.05,.55)}
    n,bits,start,powers,spread,mode,spin,tol,profile=cfg[tag]
    path=root/f'results/v20np5b_{tag}.json'
    d=dict(scope='FAA only z=0.5. Randomized quadrature diagnostics, no interval bound.',
           columns=columns,reference=refs().tolist(),replicas=[])
    if path.exists():d=json.loads(path.read_text(encoding='utf8'))
    for i in range(n):
        seed=start+1009*i
        if i<len(d['replicas']):
            r=d['replicas'][i]
            if (r['seed'],r['bits'],tuple(r['powers']),r['spread'],r['mode'],r['spin'],r['tol'],r.get('profile',0))!=(seed,bits,powers,spread,mode,spin,tol,profile):raise ValueError('incompatible checkpoint')
            continue
        r=report(seed,bits,i%2,powers,spread,mode,spin,tol,profile=profile)
        d['replicas'].append(r)
        print(tag,i,'B',round(r['mean'][10],3),'max',round(r['peak_value'],3),flush=True)
        path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    d.update(full=summarize(d['replicas'],'mean'),prefix=summarize(d['replicas'],'prefix'))
    path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print(tag,np.round(d['full']['mean'],3),np.round(d['full']['se'],3),flush=True)
    return d
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag',nargs='?',default='pilot')
    run(p.parse_args().tag)
