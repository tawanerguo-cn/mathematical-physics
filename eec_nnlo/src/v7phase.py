"""Independent normalization of the conditional Gram measure using exact d=5 radial length."""
from scipy.special import beta,gamma
from scipy.stats import qmc
import numpy as np,json
from pathlib import Path
def cr(h,T):
    return gamma(2*h)**2/(8*gamma(h)**2*np.pi**1.5*gamma(h-.5)*gamma(h-1)*T**2)*((1-T)/T)**(1-h)
def volume(T,power=18,count=20):
    h=1.5;L=np.sqrt((1-T)/T)
    ref=np.array([1,1/3,(h+1)/(3*(3*h+1)),(h+1-T)/(3*(3*h+1))])*beta(2*h,h)
    res=[]
    for seed in range(8160,8160+count):
        a,b,c,d=qmc.Sobol(d=4,seed=seed).random_base2(power).T
        x=np.minimum(a,b);y=np.maximum(a,b)
        X=np.minimum(c,d);Y=np.maximum(c,d)
        A=np.sqrt(x*X/T);B=np.sqrt((y-x)*(Y-X)/T);C=np.sqrt((1-y)*(1-Y)/T)
        diff=np.maximum(0,np.minimum(A+B,L+C)-np.maximum(abs(A-B),abs(L-C)))
        # delta^(-1/2) dx = 2*pi/sqrt(t) after azimuth; dt=2*sqrt(t) d sqrt(t).
        val=diff*cr(h,T)*np.pi
        res.append([np.mean(val*k) for k in (1,x,x*x,x*X)])
    test=np.mean(res,axis=0);se=np.std(res,axis=0,ddof=1)/np.sqrt(count)
    score=np.abs((ref-test)/se)
    print(T,test,ref,score,flush=True)
    assert max(score)<6 and max(abs((test-ref)/ref))<.002
    return dict(T=T,power=power,n=count,mean=test.tolist(),se=se.tolist(),target=ref.tolist(),replicas=res)
if __name__=='__main__':
    out=[volume(t) for t in [.09,.41,.89]]
    (Path(__file__).resolve().parents[1]/'results/v7phase.json').write_text(json.dumps(out,indent=1)+'\n')
