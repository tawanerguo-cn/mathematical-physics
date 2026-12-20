"""Angular poles from conserved-current factorization and the raw five-leg limit."""
from v20mixsphere_edge import *
def rawedge(a,m=96,pure=False):
    k=np.arange(m)/m
    active=[j for j in range(3)if a[3+j]<a[0] and (pure or j==0)]
    if not pure:active.append(3)
    out=np.zeros((4,2))
    for h in active:
        x,y=np.meshgrid([0,.25 if h==3 else .5],k,indexing='ij')
        t=np.zeros((2*m,4));t[:,0]=h;t[:,2]=x.ravel();t[:,3]=y.ravel()
        b=local(a,t,pure=pure)
        out[h]=b[:,0].mean(),b[:,0]@b[:,1]/len(b)
    return out
def run():
    tab=[]
    for z,Z,u in examples():
        for pure in [False,True]:
            a=arg(z,Z,u)
            pred=edge(a,pure=pure)
            obs=rawedge(a,1024,pure)
            err=np.max(abs(obs-pred)/(1+abs(pred)))
            print(z,Z,pure,'err',err,'pred',pred[[0,3]],'obs',obs[[0,3]],flush=True)
            tab.append(dict(z=z,Z=Z,u=u,pure=pure,pred=pred.tolist(),observed=obs.tolist(),difference=err))
    return tab
if __name__=='__main__':
    table=run()
    (ROOT/'results/v20mixsphere_edge.json').write_text(json.dumps(table,indent=1,allow_nan=False)+'\n',encoding='utf8')
