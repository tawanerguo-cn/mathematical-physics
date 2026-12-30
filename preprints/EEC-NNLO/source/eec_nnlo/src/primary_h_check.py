"""Hold the spectral mass fixed and compare distinct angular projections."""
from primary_h import *
from primary_fixed_mc import stats,net
from multiprocessing import Pool

def fixed(v,z,u,mix):
    t=(1-u)*v[:,0]
    A=1-t;D=1-z*t
    J=(1-u)*t*t*A*A/(2*D**3*u)
    r0=u/A
    if mix:
        r=r0+(1-r0)*v[:,1]
        cr=projected(t,r,z,r0/r,v[:,2]*np.pi/4,True)
        J*=4*r*(1-r0)
    else:
        r=1-r0
        cr=projected(t,r,z,None,None,False)
        J*=r*r
    return J[:,None]*cr

def pt(i):
    d=json.loads((ROOT/'results/primary_fixed.json').read_text())
    u=d['u'];z=d['summary'][i]['z']
    x,w=roots_legendre(128)
    pp=(w/2)@fixed((x[:,None]+1)/2,z,u,False)
    ps=stats([net(lambda v:fixed(v,z,u,True),3,11,2205+100*i+j) for j in range(8)])
    rx=np.array(d['raw_PP_SS'][i]['virtual'][-1][1:])
    ry=np.array(d['raw_PS']['virtual'][-1]['BH'][i])
    rx[0]/=1.5;ry[0]/=1.5
    diff=pp-rx
    p=(ps['mean']-ry)/ps['se']
    out=dict(z=z,u=u,columns=['B','H'],PP=pp.tolist(),PS=ps,PPdiff=diff.tolist(),PSdiff=(ps['mean']-ry).tolist(),PS_pull=p.tolist())
    print(z,diff,p,flush=True)
    return out
if __name__=='__main__':
    with Pool(5) as pool:r=pool.map(pt,range(9))
    (ROOT/'results/primary_h_check.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
