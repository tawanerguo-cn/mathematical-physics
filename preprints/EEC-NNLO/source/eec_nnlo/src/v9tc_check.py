"""Independent two-angle integral before rational reduction and open-angle model."""
from v9shape import read,load,json,root
from scipy.special import roots_jacobi,hyp2f1
from v8dcangle import kernel,mp
import numpy as np
def value(p,x,y,e,a=0,b=0,c=0):
    return sum(float(w)*x**k[5]*y**k[6]*e**k[10]*a**k[2]*b**k[3]*c**k[4] for o,w in p.terms() for k in [list(map(int,o))])
def rawmean(h,t,u,n):
    f=load()
    x=1/(1+t+t*u);y=t*x;z=y*u
    q,w=roots_jacobi(n,h-1,h-1)
    l,v=roots_jacobi(n+3,h-1.5,h-1.5)
    A=(1+q[:,None])/2;R=y*z/((x+y)*(x+z))
    B=R*A+(1-R)*(1-A)+2*np.sqrt(R*(1-R)*A*(1-A))*l
    a=(x+y)*A;b=(x+z)*B;c=1-a-b
    assert min(c.flatten())>0
    data=json.loads((root/'results/v9ordered.json').read_text())
    r=[1/((1+u)*(1+t*u)),u/((1+u)*(1+t)),t*t*u/((1+t)*(1+t*u)),0]
    out={}
    for key,(p,d) in f.items():
        num=value(p,x,y,1-h,a,b,c)
        den=value(d,x,y,1-h,a,b,c)
        val=w@(num/den)@v/(w.sum()*v.sum())
        test=sum(value(read(p),t,u,h-1)/value(read(d),t,u,h-1)*(1-r0)*hyp2f1(1,1,h,r0) for (p,d),r0 in zip(data[key],r))
        test/=t*t*u*(h-1)*x**3
        out[key]=[float(val),float(test),float(abs(val-test)/(1+abs(test)))]
    return out
def image():
    mp.dps=42
    data=json.loads((root/'results/v9tc.json').read_text())
    cols={}
    for key,v in data.items():
        c=key[:3];cols[c]=cols.get(c,0)+(2 if key[-1]=='Q' else 1)*np.array(v['high'])
    out={}
    for z in json.loads((root/'results/v9dipole.json').read_text())['points']:
        n=22;r=mp.mpf('.017')
        a=[(w,kernel(mp.mpf(z),r*w)) for w in (mp.expjpi(mp.mpf(2*j)/n) for j in range(n))]
        t=[float(mp.re(mp.fsum(v*w**(-k) for w,v in a))/(n*r**k)) for k in range(5)]
        out[z]={c:np.convolve(t,k)[:5].tolist() for c,k in cols.items()}
    return out
if __name__=='__main__':
    raw={}
    for h,t,u in [(6,.61,.49),(7,.26,.78)]:
        a=rawmean(h,t,u,47);b=rawmean(h,t,u,107)
        print(h,max(r[-1] for r in a.values()),max(r[-1] for r in b.values()),flush=True)
        assert max(r[-1] for r in b.values())<2e-8
        raw[h]=dict(t=t,u=u,low=a,high=b)
    doc=dict(independent=raw,eta=1,powers=[-4,-3,-2,-1,0],points=image(),note='Triple-collinear mass extension only. No matching or overlap removal.')
    print(doc['points']['0.50'])
    (root/'results/v9tc_check.json').write_text(json.dumps(doc,indent=1)+'\n')
