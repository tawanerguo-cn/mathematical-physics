"""Independent replicas of pole-subtracted estimators, using same-event matched diagnostics."""
from v20angproposal import *
from scipy.stats import qmc
from time import perf_counter
def run(z,n,seed,scale=16):
    t0=perf_counter()
    known=target(z)
    terms=[]
    for j in range(3):
        x=grid(n,seed+787*j)
        v,g,t,u=transform(x,j,scale)
        jets=np.zeros((len(x),6,3));keep=g>0
        jets[keep]=measure(v[keep],j,z,scale)
        M=np.einsum('c,nck->nk',w,jets[:,:5])*g[:,None]
        m=1+int(j>0);L=np.log(scale)
        h=m*np.log(t)+np.log(u)+(m+1)*L/2
        a,b,c=M.T
        y=b-h*a;r=h*a
        block=h*y+(.5*h*h-(m*m+1)*L*L/24)*a
        cv=block+3*y+20*r+65*a
        terms.append(np.column_stack([a,y,r,c,block,cv]))
    t=np.stack(terms)
    ev=t.sum(0).mean(0);peak=np.max(abs(t),axis=(0,1))/len(x)
    full=ev[3];new=ev[4]+known[2]
    cv=ev[5]+known[2]-3*known[1]-20*known[3]-65*known[0]
    ref=known[4]
    result=dict(seed=seed,z=z,power=n,scale=scale,known=known.tolist(),
                means=ev.tolist(),peak=peak.tolist(),raw=full-ref,controlled=new-ref,
                shifted=cv-ref,seconds=perf_counter()-t0)
    # Angular transport is not conformal. Only the unconditioned two-pole control is valid after transport.
    result['pole_only']=full-ref+18*(ev[1]+ev[2]-known[1]-known[3])+130*(ev[0]-known[0])
    if z!='C':
        result.pop('controlled');result.pop('shifted')
    print(z,n,seed,np.round([result['seconds'],full-ref,result['pole_only']],2),'peak',np.round(peak[3:],2),flush=True)
    np.savez_compressed(root/f'results/v20angcv_rep_{z}_{seed}.npz',table=t,z=z,scale=scale,seed=seed)
    return result
def report(data):
    summary={}
    for z in ('C','0.50'):
        vals=[t for t in data['runs']if t['z']==z]
        summary[z]={}
        for key in ('raw','pole_only','controlled','shifted'):
            if key not in vals[0]:continue
            y=np.array([u[key]for u in vals])
            summary[z][key]=dict(mean=y.mean(),replica_sd=y.std(ddof=1),span=[y.min(),y.max()])
    data['summary']=summary
    data['warning']='The digital midpoint rule truncates each coordinate. Spread is not a tail estimate. Transported z uses only the global pole control.'
    (root/'results/v20angcv_replicas.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    out=dict(scope='SU(3) nf=5 nonsinglet only, diagnostic R_5 residual, no claim of precision',columns=['p0','p1','h0','naive','dilation','shifted'],runs=[])
    for i in range(4):
        for z,n in [('C',7),('0.50',5)]:
            out['runs'].append(run(z,n,22220+1001*i))
    report(out)
