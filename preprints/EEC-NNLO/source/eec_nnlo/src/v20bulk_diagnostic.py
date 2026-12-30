"""Independent held-out 4D diagnostic. No changes to physical normalization."""
from v20bulk_run import *

def diagnostics(j,raw,mode=4,rot=2):
    xyz,w=nodes(raw,j,mode)
    f=sample(j,xyz,rot,not mode&2,0,True)
    n=len(xyz)
    a,b,c,t,u=[xyz[:,k] for k in (0,1,2,5,6)]
    q=np.minimum(np.minimum(a,b),c)
    tau=lambda e:.3*(q/e)**2
    jac=lambda t,s:(2+np.log(2/s))*np.maximum(1,np.sqrt(s/t))
    dt=jac(t,tau(a));du=jac(u,tau(b) if j==0 else .38 if j==1 else .055)
    # Independent recomputation of the largest signed observations and the
    # nodes with smallest relative angle. Do not suppress or clip a tail.
    def contrib(y,w):return (y[:,:,4]@weights)*w[:,None]/n
    v=contrib(f,w)
    risk=w/np.minimum(t/tau(a),u/(tau(b) if not j else 1))
    idx=np.unique(np.r_[np.argsort(risk)[-2:],np.argsort(abs(v[:,0]))[-2:],np.argsort(np.max(abs(v),axis=1))[-2:]])
    precise=sample(j,xyz[idx],rot,not mode&2,1,True)
    dev=contrib(precise,w[idx])-v[idx]
    f[idx]=precise
    check=idx[np.max(abs(dev),axis=1)>.01]
    change=0.
    if len(check):
        ultra=sample(j,xyz[check],rot,not mode&2,2,True)
        change=float(np.max(abs(contrib(ultra-f[check],w[check]))))
        f[check]=ultra
    m=1+(j>0)
    y=f@weights
    J0=y[:,:,3]*(w/(dt*du*m))[:,None]
    Qu=(y[:,:,1]-(t<1)[:,None]*y[:,:,3])*(w/du)[:,None]
    Qt=(y[:,:,2]-(u<1)[:,None]*y[:,:,3])*(w/(dt*m))[:,None]
    z=contrib(f,w)
    k=np.argmax(abs(z[:,0]))
    return dict(chart='ABC'[j],bulk=z.sum(0).tolist(),J0=J0.mean(0).tolist(),
                pair=(Qu+(not j)*Qt).mean(0).tolist(),tri=((j>0)*Qt).mean(0).tolist(),
                colors=(f[:,:,4]*w[:,None,None]).mean(0).tolist(),
                rms=np.linalg.norm(z,axis=0).tolist(),peak=np.max(abs(z),axis=0).tolist(),
                C_peak_row=xyz[k].tolist(),C_peak_terms=y[k,0].tolist(),x87=len(idx),
                x87_max_change=float(np.max(abs(dev))),quad=len(check),quad_max_change=change)
def block(n,seed):
    ts=perf_counter()
    rows=[]
    for j in range(3):
        raw=qmc.Sobol(8,bits=48,seed=seed+787*j).random_base2(n)
        rows.append(diagnostics(j,raw))
    data=dict(power=n,seed=seed,rows=rows,seconds=perf_counter()-ts)
    for key in ('bulk','J0','pair','tri','colors'):
        data[key]=np.array([r[key] for r in rows]).sum(0).tolist()
    print(seed,round(data['seconds'],1),np.array(data['bulk']).round(1),np.array([data[k][0] for k in ('J0','pair','tri')]).round(1),flush=True)
    return data
def summarize(runs):
    out={}
    for key in ('bulk','J0','pair','tri','colors'):
        a=np.array([r[key]for r in runs])
        out[key]=dict(mean=a.mean(0).tolist(),sd=a.std(0,ddof=1).tolist(),
                      low=a.min(0).tolist(),high=a.max(0).tolist())
    return out
def generate():
    target=root/'results/v20bulk.json'
    record=dict(scope='4D double difference B only, Born SU(3) nf=5 nonsinglet. No angular transport. Diagnostics without tail bounds. K_m at m>1 is a finite-width angular weight, not a point value.',
        m=[1,4,16,64],colors=['FFF','FFA','FAA','FFf','FAf'],weights=weights.tolist(),
        mode=4,rot=2,power=8,refs_C=dict(J0=503.55793997,pair=-1363.91752701,tri=-237.34571290),runs=[])
    for seed in [81031,83263,85877,89017,91081,93763]:
        record['runs'].append(block(record['power'],seed))
        if len(record['runs'])>=2:record['summary']=summarize(record['runs'])
        target.write_text(json.dumps(record,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':generate()
