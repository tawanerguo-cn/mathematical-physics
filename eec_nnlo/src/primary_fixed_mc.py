"""Numerical production for primary_fixed. The u endpoint is not defined here."""
from primary_fixed import *
from primary_sub_mc import estimate
from scipy.special import roots_legendre
from multiprocessing import Pool
import json,time,sys
zs=list(map(float,(ROOT/'data/nine_z.txt').read_text().split()))

def stats(a):
    a=np.asarray(a)
    if not np.all(np.isfinite(a)):raise ValueError('nonfinite event average')
    return dict(mean=a.mean(0).tolist(),se=(a.std(0,ddof=1)/np.sqrt(len(a))).tolist(),samples=a.tolist())

def net(func,d,n,seed):
    v=qmc.Sobol(d,seed=seed).random_base2(n)
    b=np.concatenate([func(chunk) for chunk in np.array_split(v,2**max(n-11,0))])
    if not np.all(np.isfinite(b)):raise ValueError('nonfinite event, stop without veto')
    return b.mean(0)

def gl(n):
    a,w=roots_legendre(n)
    return (a+1)/2,w/2

def pair(t):
    i,z,u=t
    res=dict(z=z,u=u)
    t0=time.perf_counter()
    for mode,func,n,seed in [('cylinder',adapted,16,22705),('root_check',pp,14,31221)]:
        s=stats([net(lambda v:func(v,u,z),4,n,seed+100*i+j) for j in range(16)])
        res[mode]=dict(**s,seed=seed+100*i,power=n)
    res['virtual']=[]
    for n in (96,192):
        a,w=gl(n)
        v=np.column_stack([a,a,a,a])
        val=w@pp(v,u,z,True)
        B=w@pp(v,u,z)[:,1]
        res['virtual'].append([n,B,val])
    if z>4*u/(1+u)**2:
        res['SS']=estimate(u,z,14,11,12,43452+100*i)
    else:res['SS']=dict(support=False,reason='below threshold')
    print('PP',z,res['cylinder']['mean'][0],res['cylinder']['se'][0],res['root_check']['mean'][0],res['root_check']['se'][0],time.perf_counter()-t0,flush=True)
    return res

def grid(u,n):
    t,w=gl(n)
    v=np.array(np.meshgrid(t,t,[.3],[.7],indexing='ij')).reshape(4,-1).T.copy()
    f=np.outer(w,w).ravel()*6*v[:,0]*(1-v[:,0])
    v[:,0]=v[:,0]**2*(3-2*v[:,0])
    def integrand(v):
        p,K,j,a=base(v,u)
        T=pol4(p,u)
        b=np.array([j*3/32*ring(p[:,:2],K,u,T,z) for z in zs]).T
        return np.stack([b,mixed(v,u,zs,True)],axis=-1)
    y=np.concatenate([integrand(chunk) for chunk in np.array_split(v,(len(v)+511)//512)])
    return np.einsum('k,kij->ij',f,y)

def mix(u):
    v=[]
    for j in range(16):
        def f(t):
            return mixed(np.column_stack([t[:,:2],t[:,:2],t[:,2:]]),u,zs)
        v.append(net(f,5,15,89008+j))
    print('PS real',stats(v)['mean'][4],stats(v)['se'][4],flush=True)
    return dict(**stats(v),seed=89008,power=15,virtual=[dict(n=n,BH=grid(u,n).tolist()) for n in (36,60)])

def run(workers=5,u=.075):
    start=time.perf_counter()
    with Pool(workers) as pool:
        PS=pool.apply_async(mix,(u,))
        rows=pool.map(pair,[(i,z,u) for i,z in enumerate(zs)])
        PS=PS.get()
    out=dict(meaning='d C^P / (du dz) at positive u, sigma0, CF^2 Tf nf stripped, not u integrated',
      u=u,columns=['RR-A','3B/2 control'],virtual='PP [order,3B/2,H] PS [3B/2,H], GL last grid used',
      precision='replicate standard errors on stochastic sums. Grid changes separate, not bounds. Root check has integrable caustics.',
      summary=[],raw_PP_SS=rows,raw_PS=PS)
    for i,r in enumerate(rows):
        z=r['z']
        p,q=r['cylinder'],r['root_check']
        PP=p['mean'][0]+sum(r['virtual'][-1][1:])
        ps=PS['mean'][i][0]+sum(PS['virtual'][-1]['BH'][i])
        ss=r['SS']
        SS,err=(ss['mean'][0][-1],ss['se'][0][-1]) if ss.get('support',True) else (0.,0.)
        dr=abs(sum(r['virtual'][-1][1:])-sum(r['virtual'][0][1:]))
        dm=abs(sum(PS['virtual'][-1]['BH'][i])-sum(PS['virtual'][0]['BH'][i]))
        se=np.linalg.norm([p['se'][0],PS['se'][i][0],err])
        row=dict(z=z,PP=PP,PP_se=p['se'][0],PS=ps,PS_se=PS['se'][i][0],SS=SS,SS_se=err,
          sum=PP+ps+SS,mc_se=se,virtual_grid_change=dr+dm,
          root_pull=(p['mean'][0]-q['mean'][0])/np.hypot(p['se'][0],q['se'][0]))
        out['summary'].append(row)
        print(row,flush=True)
    (ROOT/'results/primary_fixed.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('elapsed',time.perf_counter()-start)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 5)
