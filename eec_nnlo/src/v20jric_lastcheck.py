"""Independent chart and angle checks for the remaining FAA detector 02 projection."""
from v20jric_lastbnd import *
from v20jric_check import ratval
from scipy.special import roots_jacobi
from math import prod
import numpy as np

def chart(bp,t,u,w,z,H):
    e=int(3*bp);assert e==3*bp
    def val(t):return t.u(bp)/t.v(bp)
    out=Q(0);original=Q(0)
    raw=source()
    for w0,z0 in ((w,z),(1-w,1-z)):
        p=1-t;h=1-t*u
        q=t*(1-z0);f=t*z0
        x=p*w0/h;y=p*(1-w0)/h;r=t*(1-u)/h
        gram=(f*x-p*r-q*y)**2-4*p*q*r*y
        aa=(p,q,f,x,y,r,1-x,1-y,1-r,1/gram)
        orig=0
        for pw,nu,eta,A,k,v in last(1,1):
            orig+=prod(a**int(m)for a,m in zip(aa,pw))*val(v)*H[k]
        original+=x*r*(x*r/q)**e*orig
        for (k,j,pw),cf in raw.items():
            orig=prod(a**int(m)for a,m in zip(aa,pw))*val(cf)*(H[k]-int(bool(k)))/gram
            out+=orig*(x*r*(x*r/q)**e if j==1 else y*r*(y*r/f)**e)
    assert original==out,(bp,original,out)
    return str(out)
def checkangular(j,f,q,bp,u,w):
    a,c,*_=slope_i(j);e=float(bp)
    m=u+w-2*u*w;d=2*(u*w*(1-u)*(1-w))**0.5
    x,weights=roots_jacobi(190,e-.5,e-.5);weights=weights/np.sum(weights)
    z=m+d*x;y=z**(a*e)*(1-z)**(c*e)
    W=[weights@y,(u-w)*(weights@(y/z)),(1-u-w)*(weights@(y/(1-z)))]
    x,weights=roots_jacobi(190,e-1.5,e-1.5)
    weights=weights/np.sum(weights)*2*e/(2*e-1)
    z=m+d*x
    value=float(weights@(z**(a*e+f)*(1-z)**(c*e+q)))
    test=sum(ratval(v,bp)*W[k]*u**i*w**l*(1-w)**m*(u-w)**h*(1-u-w)**t
                   for (i,l,m,h,t,k),v in zangular(j,f,q).items())
    return float(test),value,abs(test-value)/(1+abs(value))

def run():
    checks=[];angles=[]
    for t,u,w,z,e in ((Q(1,3),Q(2,5),Q(3,7),Q(4,9),2),(Q(6,11),Q(3,8),Q(5,9),Q(9,13),4)):
        for g in ((1,1,1),(Q(11,7),Q(9,8),Q(4,17))):
            H=dict(zip((0,'r','v','z'),(1,*g)))
            checks.append(chart(Q(e,3),t,u,w,z,H))
    for a in sorted(set((j,pw[2],pw[1])for th,j,pw in source())):
        for t,u in ((.84,.45),(.19,.47)):
            for bp in (Q(9,8),Q(13,9)):angles.append([a,t,u,str(bp),*checkangular(*a,bp,t,u)])
    print('rational',len(checks),'angular',len(angles),max(x[-1]for x in angles),flush=True)
    assert max(x[-1]for x in angles)<1e-10
    (results/'v20jric_last_det1_check.json').write_text(json.dumps(dict(charts=checks,angular=angles),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
