"""Massless boundary F0 via labeled two-photon events with two separate local antennae."""
from primary_sub import four,antenna
from abrr_wick import tensor
from abrr_tree import dot,ROOT
from primary_fixed_mc import net,stats
from scipy.special import roots_legendre
from abrr_virt_check import transition
from primary_match import mp,nlo
import numpy as np
import json

def obs(p):
    # C, z C and z^2 C
    val=np.zeros((len(p),3))
    for i in range(len(p[0])):
        for j in range(i):
            a,b=p[:,i],p[:,j]
            d=dot(a,b)
            z=d/(2*a[:,0]*b[:,0])
            val+=np.stack([6*d*(1-z)*z**k for k in range(3)],axis=1)
    return val

def sub(a,b,g,k):
    P=a+b+g
    S=dot(P,P)
    x=2*dot(a,g)/S;y=2*dot(b,g)/S
    r=b/(1-x)[:,None]
    p=P-r
    A=2*dot(p,k);B=2*dot(r,k)
    return (antenna(x,y)/S*antenna(A,B))[:,None]*obs(np.stack([p,r,k],axis=1))

def event(v):
    # Generate q,qbar,g,K by decaying the photon pair. Sibling photons labeled.
    r=v[:,4]
    u=r**2
    q,j,_=four(v,u)
    a,b,g,k=q.transpose(1,0,2)
    y=obs(q)*tensor(q,4)[:,0,None]/16
    d=sub(a,b,g,k)+sub(a,b,k,g)
    return (2*r*j)[:,None]*(y-d)

def ref(n=64):
    # Integrate the closed B functions with enhanced endpoint resolution.
    with mp.workdps(35):
        t,w=roots_legendre(n);t=(1+t)/2;w=w/2
        z=t**3*(10-15*t+6*t**2)
        weight=w*30*t**2*(1-t)**2*6*z*(1-z)
        G=np.array([float(nlo.components(x)[0]+2*nlo.identical(x)) for x in z])
        exact=[(weight*z**j)@G for j in range(3)]
        x=t**2*(3-2*t);w=w*6*t*(1-t)
        Y,V=np.meshgrid(x,x)
        Z=(1-Y)*V
        S=(1-Y)*(1-V)
        W=(1-Y)*np.outer(w,w)*(Y/Z+Z/Y+2*S/(Y*Z))
        H=transition(S,Y,Z)
        A=0.
        vals=[]
        for p in range(3):
            a=0.
            for i,j,k in [(Y,Z,S),(Y,S,Z),(S,Z,Y)]:
                r=k/((1-i)*(1-j))
                a+=3*k*(1-r)*r**p
            vals.append(np.sum(a*W*(1.5+H)))
        return 2*(np.array(exact)-vals)
def calc(i):
    return net(event,5,17,118222+i)

if __name__=='__main__':
    from multiprocessing import Pool
    a=ref(52);b=ref(84)
    print(a,b,flush=True)
    with Pool(5) as p:res=stats(p.map(calc,range(20)))
    res['reference']=b.tolist();res['ref_diff']=(b-a).tolist()
    res['pull']=((res['mean']-b)/res['se']).tolist()
    print(res['mean'],res['se'],res['pull'],flush=True)
    (ROOT/'results/primary_boundary.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
