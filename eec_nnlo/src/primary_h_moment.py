"""C parameter moment of H+1.5B for all detector pairs and SS real minus antenna."""
from primary_h import *
from primary_ss import integrand
from primary_fixed_mc import net,stats
from multiprocessing import Pool
def work(i):
    def hp(v):
        z=v[:,4]
        a=(6*z*(1-z))[:,None]*(smooth(v,z,True,1+i%2)+smooth(v,z,False,1+i%2))[:,:2]
        return np.column_stack([a,z[:,None]*a,z[:,None]**2*a])
    def ss(v):
        z=v[:,-1]
        h=integrand(v,z,False)
        a=(6*z*(1-z))[:,None]*np.column_stack([h,integrand(v,z,True)])
        return np.column_stack([a,z[:,None]*a,z[:,None]**2*a])
    a=net(hp,5,13,701145+i)
    r=net(ss,8,14,822225+i)
    def moment(j):
        x=a[2*j:2*j+2]; y=r[3*j:3*j+3]
        return np.r_[x,y,1.5*x[0]+x[1]+y.sum()]
    return [moment(j) for j in range(3)]
def run():
    with Pool(6) as p:samples=p.map(work,range(24))
    def reduce(samples):
        return dict(columns=['Bpp+Bps','Hpp+Hps','Hss','RR-A SS','1.5Bss','primary_H_and_SS'],
        first=stats(samples[::2]),second=stats(samples[1::2]),all=stats(samples))
    out=reduce([t[0] for t in samples])
    out['higher']=[reduce([t[j] for t in samples]) for j in (1,2)]
    for k in ('first','second','all'):print(k,out[k]['mean'],out[k]['se'],flush=True)
    (ROOT/'results/primary_h_moment.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
