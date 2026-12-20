"""Three-body finite terms integrated against common smooth probes."""
from nsref_vv import selected,LD,ThreeBody,ROOT
from v5probe import project
import json,csv,time
import numpy as np
def vv(n,step,rmax):
    a=ThreeBody(ROOT/'refs/reference/vv_real8.so')
    t=np.arange(-13,13+step/2,step)
    z=1/(1+np.exp(-t.astype(LD)))
    data=np.array([x*(1-x)*selected(x,a,n,LD(0),rmax) for x in z])
    return np.asarray(step*project(t).T@data,float)
if __name__=='__main__':
    data=[]
    for n,h,r in [(6,.5,16),(10,.25,18),(14,.125,20)]:
        t=time.time()
        y=vv(n,h,r)
        print(n,time.time()-t,y[:,:2],flush=True)
        data.append(dict(n=n,step=h,rmax=r,h1=y.tolist()))
        (ROOT/'results/v6ab_vv.json').write_text(json.dumps(data,indent=1)+'\n')
