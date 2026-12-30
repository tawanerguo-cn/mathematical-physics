"""BDKW/MCFM finite primitive vs EERAD3 four-quark amplitude and the collinear antenna."""
import numpy as np
from scipy.special import spence
from abrr_tree import ROOT,boost,dot,eta,inv
from abrr_checks import born
from abrr_virt import bdk,eref
from singlet_born import sample
import json

def transition(w,x,y):
    # 2 A31tilde / T, with s123=1. EERAD3 2.0, core/ants.f tilda31.
    def R(a,b):return np.log(a)*np.log(b)+spence(a)+spence(b)-np.pi**2/6
    T=((w+x)**2+(w+y)**2)/(x*y)
    def half(x,y):
        return (w/(w+x)+(w+y)/x+np.log(x)*(4*w**2+2*w*x+4*w*y+x*y)/(w+y)**2
                -2*(w**2+(w+x)**2)/(x*y)*R(w,y))
    A=half(x,y)+half(y,x)-2*(x*x+y*y)/(x*y*(x+y))+4*np.log(w)*(w*w/(x+y)**2+2*w/(x+y))
    return A/T-3*np.log(w)

def massless(w,ct,u):
    E=(1+u-w)/2
    k=np.sqrt(E*E-u)
    q=np.array([1-E-k*ct,np.sqrt(w*(1-ct**2)),0.,(1-E)*ct-k])/2
    qb=np.array([1-E+k*ct,-q[1]*2,0.,-(1-E)*ct-k])/2
    K=np.array([E,0.,0.,k])
    # Integration of quadratic tensor by orthogonal rest-frame directions.
    boostp=lambda n:np.array([E+k*n[2],np.sqrt(u)*n[0],np.sqrt(u)*n[1],k+E*n[2]])/2
    axes=np.array([[2,-2,1],[1,2,2],[2,1,-2]])/3
    pp=np.array([[q,qb,boostp(n),boostp(-n)] for n in axes])
    b,h=bdk(pp)
    return h.sum()/b.sum()

def sweep():
    P=sample(9)
    pp=[]
    for x in np.logspace(-1,-7,7):
        p=P.copy()
        p[2:]*=x
        K=p.sum(axis=0)
        pp.append(boost(p,K*eta)/np.sqrt(dot(K,K)))
    b,h=bdk(np.array(pp))
    return (h/b).tolist()

def compare():
    p=np.array([sample(i) for i in range(16)])
    b,h=bdk(p)
    err=abs(np.array([born(t) for t in p])/b-1)
    axes=np.array([[2,-2,1],[1,2,2],[2,1,-2]])/3
    hb=bdk(p,axes=axes)[1]
    hc=bdk(p[:,[1,0,2,3]])[1]
    ref=eref()
    out=[]
    for q,t,k in zip(p,b,h):
        a,l=ref(q).T
        s,*_,u=inv(q)
        ee=sum(l[:2])+(16+3*np.log(u/s))*t
        out.append(dict(sij=inv(q).tolist(),B=t,H=k,EERAD=ee,ua=a.tolist(),ub=l.tolist(),
                        ua_odd=max(abs(a[:2]+a[2:]))/t,ub_even=max(abs(l[:2]-l[2:]))/t,
                        EERAD_error_over_B=abs(ee-k)/t))
    worst={name:max(a[name] for a in out) for name in ('ua_odd','ub_even','EERAD_error_over_B')}
    worst.update(born=max(err),axis=max(abs(h-hb)/b),swap=max(abs(h-hc)/b))
    return worst,out

def checks():
    m,data=compare()
    print(m)
    assert max(m.values())<1e-8
    s=sweep()
    print(s)
    assert abs(s[-1])<1e-4
    coll=[]
    for w,ct in [(.29,.46),(.74,-.53),(.7,-.76)]:
        x=(1-w)*(1-ct)/2
        y=1-w-x
        a=transition(w,x,y)
        u=[1e-3,1e-5,1e-7,1e-9,1e-11]
        vals=[massless(w,ct,t) for t in u]
        coll.append(dict(w=w,x=x,y=y,cos=ct,H_over_B=vals,mass=u,two_A31t_over_T=a))
        print(w,ct,a,vals)
        assert abs(a-vals[-1])<1e-7
    record=dict(maxima=m,points=data,soft_K_scale='10^(-1),...,10^(-7)',H_over_B_soft=s,collinear=coll)
    (ROOT/'results/abrr_virt.json').write_text(json.dumps(record,indent=2)+'\n')
if __name__=='__main__':checks()
