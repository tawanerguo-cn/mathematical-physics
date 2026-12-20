"""First weighted moment shift from the literal complementary-edge tree term.
Independent 1+(234) phase-space parameterization. Units: stripped layer C.
"""
from pathlib import Path
import json
import numpy as np
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parents[1]
CUTS=np.array([1e-8,1e-7,1e-6,1e-5,1e-4,1e-3])

def weight(a,b,c,d,e,f):
    x=a+b+c
    y=a+d+e
    z=b+d+f
    w=c+e+f
    M=1-(a*a/(x*y)+b*b/(x*z)+c*c/(x*w)+d*d/(y*z)+e*e/(y*w)+f*f/(z*w))
    return M*(38-6*np.log(a*c*d/(b*e*f)))

def sample(X):
    x,y,j,u,phi=X.T
    width=-np.log(3*CUTS[0])
    t=np.exp(-j*width)
    alpha=x*x
    gamma=(1-alpha)*y*y
    beta=(1-alpha)*(1-y*y)
    z=alpha/((alpha+beta)*(alpha+gamma))
    v=u*(1-z)+(1-u)*z+2*np.sqrt(u*(1-u)*z*(1-z))*np.cos(np.pi*phi)
    d,e,f=alpha*t,beta*t,gamma*t
    a=(1-t)*(alpha+beta)*u
    b=(1-t)*(alpha+gamma)*v
    c=1-t-a-b
    m=np.minimum.reduce((a,b,c,d,e,f))
    ok=m>=CUTS[0]
    jac=t*t*(1-t)*width*4*x*y*(1-alpha)
    a,b,c,d,e,f,t,m=[i[ok] for i in (a,b,c,d,e,f,t,m)]
    r=a+b+d
    s=b+c+f
    W=(a+c+d+f)*(a*f-c*d)
    C=-(2*b*(a+d)*(c+f)/(r*s)+(W+b*e*(c-a-d-f))/(r*t)+
         (-W+b*e*(a-c-d-f))/(s*t)+2*e*(b*e-(a+c)*(d+f))/(t*t))/(2*d*f)
    diff=(weight(f,e,d,c,b,a)-weight(a,b,c,d,e,f))*C*jac[ok]/16
    return np.array([diff[m>=cut].sum() for cut in CUTS]),jac.sum()

def run(power=18,reps=16,seed=38250):
    records=[]
    for k in range(reps):
        g=qmc.Sobol(5,seed=seed+k)
        val=np.zeros(len(CUTS))
        phase=0
        for i in range(2**(power-15)):
            d,v=sample(g.random(32768))
            val+=d
            phase+=v
        records.append(dict(seed=seed+k,shift=(val/2**power).tolist(),phase=phase/2**power))
    a=np.array([r['shift'] for r in records])
    out=dict(cuts=CUTS.tolist(),power=power,mean=a.mean(0).tolist(),
             error=(a.std(0,ddof=1)/np.sqrt(reps)).tolist(),replicates=records)
    print('dual',out['mean'],'SE',out['error'])
    (ROOT/'results/v5c_dual.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
