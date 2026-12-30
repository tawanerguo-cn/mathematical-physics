"""Independent positive-measure quadrature before the three outer Euler averages."""
from v20rb14_six import *
import numpy as np
from scipy.special import roots_jacobi,beta

def grid(n,a,b):
    u,w=roots_jacobi(n,b-1,a-1)
    return (u+1)/2,w/2**(a+b-1)

def numerical(h,x,n):
    k=p=2*h+1
    a=h-1;b=h;d=3*h
    L=1-x
    # r is the odds of u and t the odds of v. Keep the algebraic tail
    # of g in the jacobi weight, and evaluate the remaining factors directly.
    u,w=grid(n,b,a-1)
    y,Y=grid(n,d,1)
    v,Z=grid(n,1,p-1)
    r=(u/(1-u))[None,None,:]
    t=(v/(1-v))[None,:,None]
    U=u[None,None,:]
    y=y[:,None,None]
    f=1+L*y*t
    g=1+x*y*v[None,:,None]*r
    e=1+t-x*y*t
    D=1-x*y+L*y*t*(1+x*y*r)
    core=Y[:,None,None]*Z[None,:,None]*w[None,None,:]*f**(-k)*g**(-p)/beta(h,h)
    t0=core*(1-U)
    return [float(a.sum())for a in (t0,t0/e,t0*f/e,t0/D,core*U/D,y*t0/D,y*core*U/D)]

def check():
    ctx.prec=430
    h=5.375;key=0,0,1,-1,0,0
    F=polar(C(h),key,235)
    G=basis6(C(h),key,235)
    rows=[]
    for val in ['0.27','0.5','0.71']:
        x=float(val)
        u=F.values([val],155,True)[val]
        v=G.values([val],155,True)[val]
        pred=[float(z.real)for z in (u[3,0]/(1-x),u[6,0],u[7,0],*[v[i,0]/(1-x)for i in range(6,10)])]
        for n in (30,52,84):
            direct=numerical(h,x,n)
            err=[abs(z/q-1)for z,q in zip(pred,direct)]
            rows.append(dict(x=val,N=n,system=pred,integral=direct,relative=err))
            print(x,n,max(err),flush=True)
    record=dict(scope='Interior kernel only, before the three outer integrals.',h=h,key=key,
                columns=['F','Y','Z','Z0(d)','Z1(d)','Z0(d+1)','Z1(d+1)'],checks=rows)
    (root/'results/v20rb14_check.json').write_text(json.dumps(record,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':check()

