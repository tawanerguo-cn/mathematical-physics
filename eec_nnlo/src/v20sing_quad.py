"""Deterministic integral on 8 angular sectors. No clipping, no fitted coefficients."""
import argparse, json, time, numpy as np
from scipy.special import roots_legendre, hyp2f1
from v20sing import R,weights4
def grids(n,sym=0):
    ex,ew=roots_legendre(n)
    u=(ex+1)/2;w=ew/2
    def power(x,w):
        if sym==0:return x,w
        r=x**sym;t=(1-x)**sym
        return r/(r+t),w*sym*(x*(1-x))**(sym-1)/(r+t)**2
    point=[(u,w),power(u,w),(u,w),(u,w)]
    inds=np.indices((n,)*4).reshape(4,-1)
    x=np.array([q[0][k] for q,k in zip(point,inds)]).T
    a=np.prod([q[1][k] for q,k in zip(point,inds)],axis=0)
    for sec in range(8):
        v=x.copy();v[:,2]=(sec+v[:,2])/8
        yield v,a/8

def calc(z,n,sym=0):
    vals=[]
    for x,w in grids(n,sym):
        vals.append(w@weights4(x,z))
    cols=np.sum(vals,axis=0)
    phase=hyp2f1(3,3,7,z)/360
    return dict(z=z,n=n,sym=sym,sums=cols.tolist(),B=float(sum(cols[:3])),
                FG=float(sum(cols[3:7])),total=float(sum(cols[:7])),
                phase4=phase,phase_error=float(cols[7]-phase),sector=np.array(vals).tolist())
def run(args):
    t0=time.perf_counter()
    file=R/('v20sing_'+args.name+'.json')
    data={'scope':'All four-body cuts in fixed-pair recoil, kappa stripped; P, w, theta, plane angle, 8 sectors.',
          'columns':['Bqq','Bqg','Bgg','Fsame','Fcross','Gsame','Gcross','phase4'],'values':[]}
    for z in args.z:
        for n in args.n:
            row=calc(z,n,args.sym)
            data['values'].append(row)
            print(n,z,row['B'],row['FG'],row['total'],row['sums'][2],row['phase_error'],time.perf_counter()-t0,flush=True)
            file.write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('z',type=float,nargs='+')
    p.add_argument('--name',default='quad')
    p.add_argument('--sym',type=int,default=0)
    p.add_argument('--n',nargs='+',type=int,default=[4,6,8,10])
    run(p.parse_args())
