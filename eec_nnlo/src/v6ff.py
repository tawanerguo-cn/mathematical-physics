"""C_F^2 T_F n_f. Direct angular probes in the subtracted dual chart of audit3_mc."""
from pathlib import Path
import json, time, sys, csv
import numpy as np
from scipy.special import roots_legendre, expit
import audit3_mc as mc
from audit3_analyze import endpoint_array
D=Path(__file__).resolve().parents[1]/'results'
Z=np.array([.01,.05,.1,.25,.5,.75,.9,.95,.99])
T=np.log(Z/(1-Z))
def probe(t):
    v=(t[:,None]-T)**2
    return np.exp(-v/2)*((v-10)*v+15)/(8*np.sqrt(2*np.pi)*Z*(1-Z))
def weight(z):
    z=z.reshape(-1,1)
    with np.errstate(divide='ignore'):
        t=(np.log(z)-np.log1p(-z)).ravel()
    return np.column_stack([probe(np.clip(t,-45,45)),2*z*(1-z)])
def direct(i,seed=186225,rn=16,hn=13):
    old=mc.weight
    try:
        mc.weight=weight
        a=mc.work(i,rn,hn,seed,-1.75).reshape(4,10)
    finally:
        mc.weight=old
    return a
def run(n,rn=16,hn=13,start=0,seed=186225,tag='mc'):
    t=time.monotonic()
    with (D/('v6ff_'+tag+'.jsonl')).open('w') as f:
        for i in range(start,start+n):
            x=direct(i,seed,rn,hn)
            print(json.dumps(dict(i=i,rn=rn,hn=hn,seed=seed,shape=-1.75,rows=x.tolist()),allow_nan=False),file=f,flush=True)
            print(i,'elapsed',round(time.monotonic()-t,2),'MC',x[1:,:].sum(0)[[0,4,8,9]],flush=True)
def integrate_lp(k,m):
    # Exact endpoint logs on an independent rapidity chart.
    c,d=endpoint_array(k)
    t,w=roots_legendre(m)
    t*=46;w*=46
    x=expit(t);y=expit(-t)
    z=x*y
    P=np.polyval(c[::-1],-np.logaddexp(-t,0))*y+np.polyval(d[::-1],-np.logaddexp(t,0))*x
    return (w*P)@np.column_stack([probe(t),2*z])
def deterministic(n,m=512):
    g=json.loads((D/f'audit3_gl{n}.json').read_text())
    z=np.array(g['z'])
    t,w=roots_legendre(n)
    assert np.max(np.abs(z-(1+t)/2))<1e-14
    out=[]
    for k,values in zip(g['columns'],np.array(g['d']).T):
        c,d=endpoint_array(k)
        lp=np.polyval(c[::-1],np.log(z))/z+np.polyval(d[::-1],np.log1p(-z))/(1-z)
        out.append(((values-lp)*w/2)@weight(z)+integrate_lp(k,m))
    return np.stack(out)
def assemble(A,M):
    V,D3,F0,X=A
    Fmc,R,B,H=M.transpose(1,0,2)
    raw=V+D3+X-10*F0/9+R+B+H
    return raw+6*(Fmc-F0),raw,Fmc-F0,B-integrate_b()
_B=None
def integrate_b():
    global _B
    if _B is None:
        # Independently project B_f for the internal 3/2 normalization check.
        import mpmath as mp,nlo
        with mp.workdps(52):
            t,w=roots_legendre(320)
            t*=32;w*=32
            x=expit(t);y=expit(-t)
            values=np.array([float(nlo.nf(mp.mpf(1)/(1+mp.exp(-mp.mpf(str(q)))))) for q in t])
            _B=(w*x*y*1.5*values)@np.column_stack([probe(t),2*x*y])
    return _B
def show(tags):
    data=[json.loads(r) for tag in tags for r in (D/('v6ff_'+tag+'.jsonl')).read_text().splitlines()]
    assert len(set((d['seed'],d['i']) for d in data))==len(data)
    M=np.array([d['rows'] for d in data])
    gl=[deterministic(n) for n in (84,140,216)]
    (ans,raw,Ftest,Btest)=assemble(gl[-1],M)
    prev=assemble(gl[1],M)[0]
    old=assemble(gl[0],M)[0]
    res={}
    for k,p in [('FFf',ans),('raw',raw),('dGL216_140',ans-prev),('dGL140_84',prev-old),('F0check',Ftest),('Bcheck',Btest)]:
        res[k]=p.mean(0)
        if not k.startswith('dGL'):res[k+'_se']=p.std(0,ddof=1)/len(p)**.5
    with (D/'v6ff.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['obs']+list(res));w.writeheader()
        for i,z in enumerate(list(Z)+['I0']):
            w.writerow(dict(obs=z,**{k:v[i] for k,v in res.items()}))
    print('replicas',len(data))
    for key,v in res.items():print(key,v)
    print('pull F0',res['F0check']/res['F0check_se'],'B',res['Bcheck']/res['Bcheck_se'])
    ar=json.loads((D/'audit3_summary.json').read_text())['dual']
    mu,se=np.array([ar[k][0] for k in ['mean','se']])/3
    print('I0 pull vs audit3_dual',(ans.mean(0)[-1]-mu)/np.hypot(res['FFf_se'][-1],se))
    s=dict(tags=tags,streams=len(data),covariance=(np.cov(ans.T)/len(data)).tolist(),columns=['V','D3','F0','minus2X'],z=list(Z)+['I0'],deterministic=gl[-1].tolist(),onepointfive_B=integrate_b().tolist())
    (D/'v6ff_cov.json').write_text(json.dumps(s,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='show':show(sys.argv[2:] or ['mc'])
    elif sys.argv[1]=='run':run(*[f(x) for f,x in zip((int,int,int,int,int,str),sys.argv[2:])])
