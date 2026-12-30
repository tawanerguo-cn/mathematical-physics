"""Two profiles for direct density, and a separate held-out integral of the density."""
from flow_real import *
from pathlib import Path
def shape(v):
    v=v.copy()
    x=v[:,1]
    p=1.5
    d=x**p+(1-x)**p
    j=p*(x*(1-x))**(p-1)/d**2
    v[:,1]=x**p/d
    j*=p*v[:,3]**(p-1)
    v[:,3]=v[:,3]**p
    return v,j

def work(arg):
    z,seed,ex,power,adapt=arg
    def f(v):
        if adapt:v,j=shape(v)
        else:j=np.ones(len(v))
        if z is None:
            t=v[:,8]
            a=t*t;b=(1-t)**2
            u=a/(a+b)
            # use milder endpoint power to avoid a loss of precision near 1
            a=t**1.5;b=(1-t)**1.5
            u=a/(a+b)
            J=1.5*np.sqrt(t*(1-t))/(a+b)**2
            r=integrand(v,u,power)[:,[0,3]]
            w=j*J*6*u*(1-u)
            return np.column_stack([r*w[:,None]*u[:,None]**k for k in range(3)])
        return integrand(v,z,power)*j[:,None]
    return net(f,9 if z is None else 8,ex,seed)
def run(ex=14,reps=12,tag='first',seed=241000,kind=0):
    ref=json.loads((ROOT/'results/primary_match.json').read_text())['points']
    zs=[.5,.25,.75,.1,.9,.05,.95,.01,.99]
    if kind==1:zs=[None]
    if kind==2:zs=[.5]
    if kind==3:zs=[.25,.5,.75]
    start=time.time()
    out=dict(exponent=ex,replicates=reps,seed=seed,rule='seed+100*k+i, profile 2+i%2, shape=bool(i%4>=2)',
       columns=['F0','difference','logarithm','R'] if kind!=1 else ['F0_0','R0','F0_1','R1','F0_2','R2'],rows=[])
    with Pool(6) as pool:
        for k,z in enumerate(zs):
            a=[]
            for r in pool.imap(work,[(z,seed+100*k+i,ex,2+i%2,i%4>=2) for i in range(reps)]):
                a.append(r)
                if len(a)%6:continue
                val=stats(a)
                print(z,len(a),np.round(val['mean'],5),np.round(val['se'],5),time.time()-start,flush=True)
            r=np.array(a)
            det=dict(z=z,all=stats(r),a2=stats(r[::2]),a3=stats(r[1::2]),uniform=stats(r[np.arange(reps)%4<2]),adapted=stats(r[np.arange(reps)%4>=2]))
            if z is not None:
                x=float(ref[str(z)]['F0'])
                det.update(F0=x,cv6=stats(r[:,3]+6*(r[:,0]-x)))
            out['rows'].append(det)
            (ROOT/('results/flow_prod_'+tag+'.json')).write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':
    run(*[f(x) for f,x in zip((int,int,str,int,int),sys.argv[1:])])
