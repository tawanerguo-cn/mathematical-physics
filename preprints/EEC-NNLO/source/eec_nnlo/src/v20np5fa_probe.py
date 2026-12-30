"""Small deterministic Sobol blocks for face diagnostics and independent pole checks."""
from v20np5fa_real import *
from scipy.stats import qmc
import json,sys
def write(name,data):
    f=root/('results/v20np5fa_'+name+'.json')
    part=work/(name+'.partial')
    part.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    part.replace(f)
def load(name):return json.loads((root/('results/v20np5fa_'+name+'.json')).read_text(encoding='utf8'))
def block(z,seed,n=12,mode=3,beta=3,power=2.5,cut=1/64,long=False,tiny=1e-30):
    n0=2**n
    x=qmc.Sobol(7,scramble=True,seed=seed).random_base2(n)
    t=x[:,4].copy()
    x[:,4]=np.minimum(np.nextafter(1.,0.),1-t**beta)
    jac=beta*t**(beta-1)
    Y=evaluate(z,cells(),x,cut=cut,tiny=tiny,power=power,mode=mode,split=True,long=long)*jac[:,None,None]
    assert np.isfinite(Y).all()
    U=Y.sum(1);V=Y[:,4:].sum(1)
    idx=np.array([np.argmax(abs(v[:,4]))for v in [U,V,*np.moveaxis(Y,1,0)]])
    return dict(z=z,n=n,mode=mode,beta=beta,power=power,cut=cut,tiny=tiny,seed=seed,
                split=Y.mean(0).tolist(),cov=np.cov(U.T).tolist(),covang=np.cov(V.T).tolist(),
                prefixes=[Y[:n0//p].mean(0).tolist()for p in (2,4,8)],
                worst=x[idx].tolist(),maxima=(Y[idx]/n0).tolist())
def counter(z):
    n=32 if z==.5 else 26
    return np.array(load('counter_%s_%s_3_1'%(z,n))['sum'])
def probe(z,tag,start,reps,n,**kw):
    t=time.perf_counter();Y=[]
    for j in range(reps):
        key='probe_%s_%s_%d'%(tag,z,start+j)
        f=root/('results/v20np5fa_'+key+'.json')
        if f.exists():a=load(key)
        else:a=block(z,start+j,n,**kw);write(key,a)
        assert a['n']==n
        Y.append(a['split'])
        u=np.array(Y).sum(1)+counter(z)
        print(key,'val',u[-1].round(4),'mean',u.mean(0).round(4),'sem',(u.std(0)/np.sqrt(max(1,j))).round(4),'sec',round(time.perf_counter()-t,1),flush=True)
    return np.array(Y)
if __name__=='__main__':probe(.5,'first',72000,6,12)
