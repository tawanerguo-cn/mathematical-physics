"""Independent unexpanded RRg numerator in the Gram chart of v8 and open-angle coefficient at d=2+2h."""
from v10ellangle import *
from v10ell import rrblocks,E,Q
from scipy.special import betaincinv
from scipy.stats import qmc
from itertools import combinations_with_replacement
@lru_cache(None)
def original(d):
    inds=list(combinations_with_replacement(range(10),2))
    g=np.zeros((len(inds),len(inds)))
    for col,w,e,p in rrblocks('RRg'):
        if col=='FFA' and tuple(sorted(e))==E:
            for m,v in p.terms():
                i,j,k,l=[i for i,u in enumerate(m) for _ in range(int(u))]
                g[inds.index((i,j)),inds.index((k,l))]+=float(w(-Q(str(Fraction(d))))*v)
    return inds,g
def event(s,d):
    inds,g=original(d)
    w=np.array([s[i]*s[j] for i,j in inds])
    return np.sum((g@w)*w,axis=0)
def refs(z,d,k,seed):
    h=1+d
    s,v,l,r,x,b,g,w=qmc.Sobol(8,scramble=True,seed=seed).random_base2(k).T
    S=betaincinv(2*d,4*h,s)
    v=betaincinv(2*h,2*h,v)
    M=1-z+z*S;L=1-S;V=1-v
    H=M+z*L*v
    T=z*S/M
    a=L*v;bb=L*M*V/H;c=z*L**2*v*V/H
    l=betaincinv(h,2*h,l)
    R=l+(1-l)*betaincinv(h,h,r)
    x=betaincinv(h,h,x)
    b=2*betaincinv(h-.5,h-.5,b)-1
    g=2*betaincinv(h-.5,h-.5,g)-1
    w=2*betaincinv(d,d,w)-1
    Y=R+T*(1+l-2*R)+2*b*np.sqrt(T*(R-l)*(1-R)*(1-T))
    A=R*Y/T;t=A-l;xi=l/A
    y=x+(1-2*x)*xi+2*g*np.sqrt(x*(1-x)*xi*(1-xi))
    r1=R*x;r2=R*(1-x);r3=1-R
    q1=Y*y;q2=Y*(1-y);q3=1-Y
    i=t+r1*q1/T-r2*q2/T;u=1/T-1-t-r3*q3/T
    D1=4*l*t*x*(1-x)*(1-g*g);D2=4*(1-T)/T*(R-l)*(1-R)*(1-b*b)
    j=(r1*q3+q1*r3)/T+(-i*u+w*np.sqrt(D1*D2))/(2*t)
    assert min(j)>0 and min(1-l-j)>0
    num=event([c,a*r1,a*r2,a*r3,bb*q1,bb*q2,bb*q3,S*l,S*j,S*(1-l-j)],d)
    val=num/(M*H**(2*h)*(S+a)*(S+bb)*r1*q2*j*(1-l-j))
    norm=(np.exp(-np.euler_gamma*d)*gamma(h)/gamma(2*h))**3/h*(z*(1-z))**d/(2*beta(h,h))
    return float(np.mean(val)*beta(2*d,4*h)*beta(2*h,2*h)*beta(2*h,h)*norm)
def verify():
    out={}
    for z,d in ((.29,1.5),(.5,1.5),(.78,1.5)):
        pred=[float(np.real(evalz(z,d,*params)/d**5)) for params in [(24,36,14),(44,66,18)]]
        print(z,pred,flush=True)
        arr=np.array([refs(z,d,14,i+613) for i in range(16)])
        out[str(z)]=dict(d=d,compiled=pred,gram=arr.tolist(),mean=arr.mean(),replica=arr.std(ddof=1)/4,scaled_deviation=(arr.mean()-pred[-1])/(arr.std(ddof=1)/4))
        print(arr.mean(),arr.std(ddof=1)/4,out[str(z)]['scaled_deviation'],flush=True)
    (root/'results/v10ellcheck.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':verify()
