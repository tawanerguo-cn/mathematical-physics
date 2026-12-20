"""Fixed-parent quadrature of one and two-neighbour Gaussian sources."""
import numpy as np
from math import factorial,comb
from scipy.special import roots_jacobi,poch
from v20jetF13 import results,json

def quad(n,a,b):
    u,w=roots_jacobi(n,b-1,a-1)
    return (1+u)/2,w/w.sum()

def moments(degree,h,x,n):
    p=np.array([.7,-.6]);r=np.array([-.3,.2]);q=np.array([.31,1.14])
    t,w=quad(n,degree,h-degree)
    if degree==1:
        k=x*t;l=0.;s=x*(1-t)
    else:
        z,v=quad(n,1,1)
        k=x*t[:,None]*z;l=x*t[:,None]*(1-z)
        s=x*(1-t[:,None]);w=w[:,None]*v
    H=k*(p@p)+l*(r@r)+(k*l/s)*((p-r)@(p-r))
    W=w*np.exp(-H)
    V=s/x**2
    shift=k[...,None]*p+np.asarray(l)[...,None]*r
    m2=np.sum(shift**2,axis=-1)/x**2
    mq=(shift@q)/x
    ans=[]
    for m in range(4):
        for j in range(4-m):
            u=z=0.
            for i in range(j//2+1):
                c=factorial(j)/factorial(i)/factorial(j-2*i)
                raw=c*(V*(q@q)/4)**i*mq**(j-2*i)
                source=c*(s*(q@q)/4)**i*(x*mq)**(j-2*i)
                for f in range(m+1):
                    cc=comb(m,f)
                    u+=cc*raw*m2**f*V**(m-f)*poch(h+j-i+f,m-f)
                    z+=cc*source*H**f*poch(h-degree+i,m-f)/x**(m+j)
            a=np.sum(W*u)/W.sum();b=np.sum(W*z)/W.sum()
            ans.append(dict(degree=degree,h=h,x=x,m=m,j=j,raw=float(a),source=float(b),
                            scaled=float(abs(a-b)/(1+abs(a)))))
    return ans
def run():
    data=[z for h,x in ((6.,.43),(7.25,1.3))for k in (1,2)for z in moments(k,h,x,72)]
    print('fixed parent tests',len(data),max(t['scaled']for t in data))
    assert max(t['scaled']for t in data)<3e-10
    (results/'v20jetF13_radial.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
