"""Regularized disk automorphism, shallower pair powers and anchor tests."""
from v20mixsphere_edge import *
def projection(a,pure=False):
    base=edge(a,pure=pure);z=a[0];u=a[3:]
    target=base.copy()
    for h,r in enumerate(u):
        if r<z:target[h,1]+=target[h,0]*np.log((z-r)/(z*(1-r)))
    def radial(n,method):
        val=integral(a,n,2*n,pure=pure,method=method)
        ref=target if method&16 else base
        err=np.max(abs(val[:,:2]-ref)/(1+abs(ref)))
        return dict(n=n,method=method,pole=float(val[:,0].sum()),edge=float(val[:,1].sum()),
                    ring_error=err,finite=float(val[:,1:].sum()))
    tab=[radial(8,9),radial(28,9),radial(32,25)]
    return tab
if __name__=='__main__':
    data=[]
    for z,Z,u in examples()[2:]:
        a=arg(z,Z,u)
        for pure in [False,True]:
            t=projection(a,pure)
            print(z,Z,pure,[v['finite']for v in t],t[-1]['ring_error'],flush=True)
            data.append(dict(z=z,Z=Z,u=u,pure=pure,levels=t))
    (ROOT/'results/v20mixsphere_switch.json').write_text(json.dumps(data,allow_nan=False,indent=1)+'\n',encoding='utf8')
