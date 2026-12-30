"""Locate and re-evaluate the largest node of one independent scramble."""
from v20mixgg import batch,local,np,qmc,json,ROOT
def check(seed=542674,z=.5):
    src=json.loads((ROOT/'results/v20mixgg_0.5_18_542671_443.json').read_text(encoding='utf8'))
    cfg=src['config']
    q=qmc.Sobol(7,scramble=True,seed=seed)
    height=0
    for _ in range(1<<(cfg['m']-14)):
        u=q.random(1<<14)[:,cfg['order']]
        y=batch(u,z,mode=cfg['mode'])
        a=abs(y[:,:4,3].sum(1))
        j=np.argmax(a)
        if a[j]>height:height=a[j];x=u[j].copy();v=y[j].copy()
    h=batch(x,z,mode=cfg['mode'],prec=True,tiny=1e-44)[0]
    print('node',x,v,'height',height,'ld',h,'max difference',np.max(abs(h-v)),flush=True)
    assert np.max(abs(h-v)/(1+abs(h)))<1e-5
    u=1-x[2]**2*np.exp(2j*np.pi*x[5])
    out=dict(seed=seed,input=x.tolist(),result=v.tolist(),extended=h.tolist(),
             root_beta=float(x[0]),lambda_width=float(x[1]**3),t=float(x[2]**2),
             distance_to_one=float(abs(u)),pair_ratio_squared=float(abs((2-u)/u)**4))
    (ROOT/'results/v20mixgg_tail.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':check()
