"""Independent quadrature checks of polynomial truncations and untruncated Gs only."""
from phase_mom3 import ROOT
from singlet_born import Gs,sample
from singlet_rv import sym
from singlet_rv_mc import four
from s4m3 import path
from scipy.special import roots_legendre,spence
from scipy.stats import qmc
from math import comb
import numpy as np
import json

def direct(s,order=None):
    a,b,c,d,e,f=s
    x1,x2,x3,x4=X=(a+b+c,a+d+e,b+d+f,c+e+f)
    P=Gs(*s)/32
    D=0
    if order is not None:
        L,K,J=order
        P=P*(1-(1-a)**L)*(1-(1-f)**L)
        for x in X:P=P*(1-x**K)
    for t,h,sign in [(b,x1*x3,1),(c,x1*x4,-1),(d,x2*x3,-1),(e,x2*x4,1)]:
        if order is None:
            l=np.log(t)
            z=t/h
            D+=sign*(l*l+22*l/3-np.log(z)**2-2*spence(z))
        else:
            H=0.
            for n in range(1,J+1):
                D+=sign*(2*H-22/3)*(1-t)**n/n
                H+=1/n
                pol=sum(comb(n+j-1,j)*(1-h)**j for j in range(J+1-n))
                D-=sign*2*H*(h-t)**n*pol/n
    return P*D

def inv(p):
    return [2*(p[:,i,0]*p[:,j,0]-(p[:,i,1:]*p[:,j,1:]).sum(axis=1))
            for i in range(4) for j in range(i+1,4)]
def GL(z,N):
    # Independent direct four-vector quadrature, no angular moment recurrence.
    def axis(n):
        x,w=roots_legendre(n)
        return (x+1)/2,w/2
    H=8*N-1
    (t,u),(r,v),(k,w)=axis(60 if z<.9 else 112),axis(H+4),axis(1+H//2)
    phi=(np.arange(H+2)+.483)/(H+2)
    b,c,d=np.meshgrid(r,k,phi,indexing='ij')
    weights=np.broadcast_to(v[:,None,None]*w[None,:,None]/len(phi),b.shape).ravel()
    out=np.zeros((N,2))
    for a,j in zip(t,u):
        p,measure=four([np.full(b.size,a),b.ravel(),c.ravel(),d.ravel()],z)
        for g,q in enumerate((p,p[:,[0,2,1,3]])):
            s=inv(q)
            for n in range(1,N+1):
                out[n-1,g]+=j*np.dot(weights,measure*direct(s,(n,n,n)))*(2+2*g)
    return out
def fast(z,v,order=None):
    t,h,k,p=v.T
    A1=(1-t)/(1-z*t)
    out=[]
    for cross in (False,True):
        r=(h if cross else 1-h*h)*A1
        g=z*t*r
        m=(1-t)*(1-h if cross else h*h)
        A=t-g
        B=r-g
        Z=g*m/(A*B)
        u=k*k if cross else k
        v=1-Z-u+2*Z*u+2*np.sqrt(Z*(1-Z)*u*(1-u))*np.cos(2*np.pi*p)
        measure=A1*(t*r)**2/2
        if not cross:
            s=g,A*u,A*(1-u),B*(1-v),B*v,m
            out.append(2*measure*2*h*direct(s,order))
        else:
            # Mixture of importance distributions 1/(2 sqrt(u)) and 1/(2 sqrt(v)).
            c=0
            for x,y in [(u,v),(v,u)]:
                s=A*x,g,A*(1-x),B*(1-y),m,B*y
                c+=direct(s,order)/2
            out.append(4*measure*c*4/(1/np.sqrt(u)+1/np.sqrt(v)))
    out.append(out[0]+out[1])
    assert np.isfinite(out).all()
    return np.array(out).mean(axis=1)

def check_importance(refined=False):
    order=(3,3,3)
    seeds=list(range(88342,88366) if refined else range(54571,54583))
    power=17 if refined else 15
    ref=json.loads(path(*order).read_text())
    out=dict(order=order,seeds=seeds,power=power,z={})
    for z in ['0.1','0.5','0.9']:
        val=ref['nine_z'][z]['sum']
        exact=np.array([float(val[k]) for k in ['same','cross','both']])
        data=np.stack([fast(float(z),qmc.Sobol(4,scramble=True,seed=i).random_base2(power),order) for i in seeds])
        mu=np.mean(data,axis=0)
        se=np.std(data,axis=0,ddof=1)/len(seeds)**.5
        pull=(mu-exact)/se
        print('importance',z,pull,flush=True)
        out['z'][z]=dict(exact=exact.tolist(),mean=mu.tolist(),se=se.tolist(),pull=pull.tolist())
    (ROOT/('results/s4m3_importance_refined.json' if refined else 'results/s4m3_importance.json')).write_text(json.dumps(out,indent=2)+'\n')
    assert max(abs(t) for w in out['z'].values() for t in w['pull'])<6

def run():
    check_importance()
    check_importance(True)
    p=np.array([sample(i) for i in range(13)])
    d=sym(p)
    err=np.max(np.abs(d['matched']-d['F']-direct(inv(p))))
    print('matched minus F',err,flush=True)
    assert err<1e-10
    out=dict(source_check=float(err),finite_orders={},untruncated={})
    ref=[json.loads(path(n,n,n).read_text()) for n in range(1,4)]
    for z in ('0.1','0.5','0.9'):
        y=GL(float(z),3)
        q=np.array([[float(d['nine_z'][z]['sum'][k]) for k in ('same','cross')] for d in ref])
        err=abs(q-y)
        print(z,'finite abs max',np.max(err),flush=True)
        out['finite_orders'][z]=dict(independent=y.tolist(),series=q.tolist(),absolute_error=err.tolist())
        assert np.max(err)<2e-12
    seeds=[26790+i for i in range(12)]
    power=15
    out.update(power=power,seeds=seeds)
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        y=np.array([fast(float(z),qmc.Sobol(4,scramble=True,seed=i).random_base2(power)) for i in seeds])
        r=dict(mean=y.mean(axis=0).tolist(),se=(y.std(axis=0,ddof=1)/len(seeds)**.5).tolist())
        print(z,'direct',r['mean'][-1],r['se'][-1],flush=True)
        out['untruncated'][z]=r
    (ROOT/'results/s4m3_check.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
