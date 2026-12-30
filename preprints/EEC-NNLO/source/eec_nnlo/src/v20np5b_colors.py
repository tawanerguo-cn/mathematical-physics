"""Non-flavour double differences with the detector reference.
Two physically distinct triangle partitions and a soft-dependent radial proposal.
"""
import json
from scipy.stats import qmc
from v20np5 import np,root,read,reference
from v20np5b import pivot,fresh,point,radii,folder
from v20np5b_run import terms
from v20np5b_tri import hard
def refs(z,color):
    a=read('v20angtri_assemble')['points'][f'{z:.2f}']
    pole=reference(z)[0][color]
    independent=hard(z)*(9/4,11/2,0)[color]
    return np.array([pole[0],2*a['triple'][color][0],pole[1]-independent])
def sample(u,z,color,mode,par,orient,spin,tol,ref):
    powers,spread,profile,depth=par
    x=pivot(u,powers=powers,orientation=orient,options=fresh,spread=spread,profile=profile)
    _,inv=radii(u[:,3:5],x[:,12],powers,profile)
    if depth:
        # A narrow detector support can open at x_l near z/(1-z) or at
        # x_3+x_4 near that value on a common collinear line.
        v=x[:,6:8]
        a=x[:,12]
        b=v/(1-v)
        b=np.c_[b,b.sum(1)]
        delta=np.min(abs(z-(b/(1+b))),axis=1)
        extra=np.minimum(np.min(v,axis=1),np.maximum(delta,1.e-12))
        S=(a*(1-a))**profile*extra**depth
        L=np.log1p(1/S)[:,None]
        w=u[:,3:5];p=np.array(powers[2:4])
        x[:,8:10]=2*(S[:,None]*np.expm1(w*L))**p
        n=-np.expm1(-L*w)/(L*p)
        x[:,-1]*=(inv/n).prod(1);inv=n
    y=point(x,z=z,full=True,spin=spin,tol=tol,mode=mode,power=0,color=color)
    v=terms(x,y,inv[:,0],inv[:,1],ref)
    q=v[:,[9,11,10]]-v[:,4:6].sum(1)[:,None]
    return np.c_[q,v[:,2:4]-v[:,4:6],v[:,4:9],v[:,0]],x,y
settings={'main':(3,((1.45,1.45,1.325,1.325,1.8),1.2,.63,.27)),
          'other':(4,((1.35,1.35,1.55,1.55,1.95),1.05,.55,.15))}
columns=['B','B_taper_no_input','B_taper','pair_change','tri_change','pair_null','tri_null','pair_pole','2tri_pole','corner','Bnew']
def one(z,c,tag,bits,seed,orient,ref):
    mode,par=settings[tag]
    u=qmc.Sobol(8,bits=48,seed=seed,scramble=True).random_base2(bits)
    v,x,y=sample(u,z,c,mode,par,orient,3,.05,ref)
    if not np.isfinite(v).all():raise ArithmeticError('nonfinite')
    J=x[:,-1];n=len(x);d=J*y[:,14]
    js=np.unique(np.r_[np.argsort(abs(v[:,0]))[-4:],np.argsort(d)[-2:]])
    strict,xx,yy=sample(u[js],z,c,mode,par,orient,3,1.e-5,ref)
    folder.mkdir(exist_ok=True,parents=True)
    np.savez(folder/f'colors_{c}_{seed}.npz',u=u,v=v,x=x,y=y)
    peak=int(np.argmax(abs(v[:,0])))
    return dict(seed=seed,orientation=orient,mean=v.mean(0).tolist(),prefix=v[:n//2].mean(0).tolist(),
                rms=float(v[:,0].std()),l1=float(np.mean(abs(v[:,0]))),peak=peak,peak_value=float(v[peak,0]/n),
                checked=js.tolist(),strict_change=float(abs(strict[:,0]-v[js,0]).sum()/n),
                mean_estimate=float((J*y[:,13]).mean()),strict_estimate=float(np.dot(yy[:,13],J[js])/n),
                recovered=y[:,15:17].sum(0).tolist())
def stat(rows,key):
    a=np.array([r[key] for r in rows])
    return dict(mean=a.mean(0).tolist(),se=(a.std(0,ddof=1)/np.sqrt(len(a))).tolist())
def run(z,c,tag,bits,count):
    mode,par=settings[tag]
    name=f'v20np5b_c{c}_{z}_{tag}_{bits}'
    path=root/'results'/f'{name}.json'
    ref=refs(z,c)
    d=dict(columns=columns,z=z,color=c,tag=tag,bits=bits,mode=mode,parameters=par,refs=ref.tolist(),replicas=[])
    if path.exists():
        d=read(name)
        if d['parameters']!=json.loads(json.dumps(par)):raise ValueError('settings')
    for j in range(len(d['replicas']),count):
        s=2018999+c*100003+int(z*1.e5)+int(tag=='other')*500009+2003*j
        r=one(z,c,tag,bits,s,j%2,ref)
        d['replicas'].append(r)
        print(c,z,tag,j,'B',round(r['mean'][0],2),'peak',round(r['peak_value'],2),
              'rms',round(r['rms']),flush=True)
        path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    d['full']=stat(d['replicas'],'mean');d['prefix']=stat(d['replicas'],'prefix')
    path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('full',np.round(d['full']['mean'],2),np.round(d['full']['se'],2))
    return d
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('z',type=float,choices=[.25,.5,.75])
    p.add_argument('color',type=int,choices=[0,1,2])
    p.add_argument('tag',choices=list(settings));p.add_argument('bits',type=int)
    p.add_argument('count',type=int)
    a=p.parse_args();run(a.z,a.color,a.tag,a.bits,a.count)
