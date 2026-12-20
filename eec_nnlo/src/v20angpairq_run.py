from v20angpairq import *
from v20angcv import read
def verify(n,seeds,tag,speed=True,z="C",power=0,resolve=False,**kwargs):
    mu=np.array(read("v20angtri_assemble")["points"]['C']["pair_pole_by_difference"])
    w0=np.array(read("v20angtri_assemble")["points"]['C']["known_residual_shift"])
    exact=2*np.array(read('v19extend')['points']['C']['values'],float)[:,:2]
    out=dict(n=n,seeds=seeds,speed=speed,z=z,power=power,resolve=resolve,kwargs=kwargs,results=[])
    path=root/f'results/v20angpairq_{tag}.json'
    if path.exists():
        previous=json.loads(path.read_text(encoding='utf8'))
        assert all(previous[k]==v for k,v in out.items() if k!='results')
        out['results']=previous['results']
    for seed in seeds:
        if any(t['seed']==seed for t in out['results']):continue
        mid=np.zeros((3,6,5,8))
        for i,p in enumerate((1,0,3)):
            for j in range(6):
                v=inputs(n,seed+13*i+97*j)
                kw=dict(kwargs)
                if resolve and j%3==0:kw.update(powers=(3.2,1.8,1.65,1.65,1.8))
                mid[i,j]=sweep(p,v,j,speed=speed,z=z,power=power,**kw).mean(0)
        a=mid.sum((0,1))
        pole,finite=(a[:,:6].reshape(5,3,2).sum(1)).T
        c=w@a
        item=dict(seed=seed,raw=mid.tolist(),total=a.tolist(),pole=w@pole,finite=w@finite)
        if z=='C':
            item.update(pole_error=w@(pole-mu),endpoint_error=(w@(a[:,6:]-exact)).tolist(),finite_control=w@(finite+17*(pole-mu)),shifted_control=w@(finite+17*(pole-mu)+w0))
        print({k:v for k,v in item.items()if k not in ('raw','total')},flush=True)
        out['results'].append(item)
        (root/f'results/v20angpairq_{tag}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    verify(11,[61711,64439,67033,70823,74831,77003],"resolved",resolve=True)
