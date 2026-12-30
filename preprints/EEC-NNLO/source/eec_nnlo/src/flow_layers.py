"""Physical u slabs evaluated without any mass-zero deformation or logarithm."""
from flow_production import shape
from flow_real import *
def channels(val,u):
    return np.column_stack([val*((u>10**(-k-1))&(u<=10**(-k))) for k in range(4)])
def work_slab(arg):
    seed,power,exp,z=arg
    def f(v):
        v,j=shape(v)
        r=v[:,7]
        a=local5(v,r**2,z,power,project=channels)
        return (4*j/(3*r))[:,None]*a
    return net(f,8,exp,seed)
def layers(ex=15,reps=18,z=.5):
    point=json.loads((ROOT/'results/primary_match.json').read_text())['points'][str(z)]
    F0=float(point['F0'])
    target=json.loads((ROOT/'results/primary_slice.json').read_text())
    i=target['z'].index(z)
    ref=np.array([[x['subtracted'][k][i] for x in target['decades'][:4]] for k in ['mean','se']])
    start=time.time()
    with Pool(6) as pool:
        rows=[]
        for v in pool.imap(work_slab,[(1417411+i,2+i%2,ex,z) for i in range(reps)]):
            rows.append(v-(2/3)*np.log(10)*F0)
            if len(rows)%6:continue
            a=stats(rows)
            print(len(rows),a['mean'],a['se'],time.time()-start,flush=True)
            a.update(z=z,reference=ref.tolist(),seed='1417411+i',exponent=ex,pull=((a['mean']-ref[0])/np.hypot(a['se'],ref[1])).tolist())
            (ROOT/'results/flow_layers.json').write_text(json.dumps(a,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':layers()
