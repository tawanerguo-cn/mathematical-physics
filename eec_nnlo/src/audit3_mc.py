"""Independent randomized endpoint-moment runs for the subtracted primary contribution."""
from audit3_gl import D,N,weight
from primary_local import local,dot
from primary_h import smooth
from primary_ss import integrand
from scipy.stats import qmc
import numpy as np
import json,time,sys

def pair(p,q):
    k=2*p[:,0]*q[:,0]
    z=dot(p,q)/k
    if np.any((z< -1e-8)|(z>1.00000001)): raise ValueError('outside physical interval',z.min(),z.max())
    return k[:,None]*weight(np.clip(z,0.,1.))
def measure(p):
    return sum(pair(p[:,i],p[:,j]) for i in range(len(p[0])) for j in range(i))
def cross(p,K,a):
    W=measure(p)
    R=0
    for i in range(p.shape[1]):
        f=p[:,i]
        h=pair(f,K)
        W+=h
        R=R+pair(f,a)+pair(f,K-a)-h
    return W,R

def endpoint(x,r):
    d=x**r+(1-x)**r
    return x**r/d,r*(x*(1-x))**(r-1)/d**2

def rotate_chart(v,r):
    # MIS of the p/r and a collinear axes in the q-K rest frame.
    # At fixed recoil fractions their relative angle is independent of q=u/e^2.
    v=v.copy()
    rho=v[:,2]
    v[:,3]=v[:,3]**1.5
    beta=v[:,3]
    x=rho*beta/2;y=rho-x
    l=(1-x-y)/(1-x);g=y/(1-x)
    A=(l-x*g)/(1-y);B=2*np.sqrt(x*l*g)/(1-y)
    a=v[:,4]
    rotate=a>=.5
    ph=2*np.pi*(a*2%1.)
    t=endpoint(v[:,1],r)[0]
    ct=2*t-1;st=2*np.sqrt(t*(1-t))
    u=st*np.cos(ph);s=st*np.sin(ph)
    cp=np.where(rotate,B*u+A*ct,ct)
    up=np.where(rotate,A*u-B*ct,u)
    ca=np.where(rotate,ct,A*ct-B*u)
    v[:,1]=np.where(rotate,(1+cp)/2,t)
    v[:,4]=(np.arctan2(s,up)/(2*np.pi))%1.
    def density(c):
        d=(1+c)*.5
        g=(1-c)*.5
        return (g*d)**(1/r-1)/(r*(g**(1/r)+d**(1/r))**2)
    j=2/(density(cp)+density(ca))
    j*=1.5*beta**(1/3)
    if not np.all(np.isfinite(j)&(j>0)):raise ValueError('invalid chart weight')
    return v,j

def real(v,r=1.):
    if r<0:v,j=rotate_chart(v,-r)
    elif r==1.:j=np.ones(len(v))
    else:
        v=v.copy()
        v[:,1],j=endpoint(v[:,1],r)
        p=r*v[:,3]**(r-1)
        v[:,3]=v[:,3]**r
        j*=p
    q=v[:,7]**2
    zero=local(v,0.,cross,measure)
    finite=local(v,q,cross,measure)
    return j[:,None]*np.column_stack([zero,(2/3)*((finite-zero)*(2/v[:,7,None])+2*np.log(v[:,0,None])*zero)])

def sample(fn,d,n,seed):
    pts=qmc.Sobol(d,seed=seed).random_base2(n)
    ans=0
    for p in np.array_split(pts,2**max(0,n-10)):
        x=fn(p)
        if not np.isfinite(x).all():raise ValueError('nonfinite event',seed,np.where(~np.isfinite(x))[0][:6])
        ans+=x.sum(axis=0)
    return ans/len(pts)

def qz(t,a):
    # uniform rapidity over [a,1-a] redilated onto 0<z<1
    b=np.log((1-a)/a)
    v=1/(1+np.exp((1-2*t)*b))
    return (v-a)/(1-2*a),2*b*v*(1-v)/(1-2*a)

def work(i,rn,hn,seed,shape):
    def hp(v):
        z,j=qz(v[:,4],.004 if i%2 else .008)
        terms=(smooth(v,z,True,1+i%2)+smooth(v,z,False,1+i%2))[:,:2]
        W=weight(z)*j[:,None]
        return np.column_stack([W*terms[:,0,None],W*terms[:,1,None]])
    def ss(v):
        z,j=qz(v[:,-1],.004 if i%2 else .008)
        H=integrand(v,z,False)
        R0,B=integrand(v,z,True).T
        W=weight(z)*j[:,None]
        return np.column_stack([W*B[:,None],W*(H+R0)[:,None]])
    r=sample(lambda x:real(x,shape),8,rn,seed+i)
    h=sample(hp,5,hn,seed+100+i)
    s=sample(ss,8,hn+1,seed+200+i)
    h1,h2=np.split(h,2)
    s1,s2=np.split(s,2)
    return np.r_[r,1.5*h1+s1,h2+s2].reshape(4,2,-1)

def run(tag,rn,hn,reps,seed,shape):
    out=dict(rn=rn,hn=hn,sn=hn+1,reps=reps,seed=seed,shape=shape,N=N.tolist(),columns=['F0','R','B1.5','H+RRss'],rows=[])
    start=time.time()
    for i in range(reps):
        x=work(i,rn,hn,seed,shape)
        print(i,'dur',time.time()-start,x[:,0,[0,10,16,22]].ravel(),flush=True)
        out['rows'].append(x.tolist())
        (D/('audit3_mc_'+tag+'.json')).write_text(json.dumps(out,allow_nan=False,indent=1)+'\n')
if __name__=='__main__':run(*[f(x) for f,x in zip((str,int,int,int,int,float),sys.argv[1:])])
