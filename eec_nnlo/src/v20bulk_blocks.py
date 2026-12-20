"""Closed-block parametrization for B, with logarithmic radial damping.
The finite-variance statement is for exact arithmetic, not for the DLL.
"""
from v20bulk import *
from itertools import product

def damp(q,p,span=0.,strength=.035):
    l=-np.log(q)
    return np.exp(-p*l-strength*l*l-span*(1-q)),(p+2*strength*l)/q+span

def block(q,j,perm,swap,up_t,up_u):
    """One of 48 smooth-interior pieces per chart. No label probabilities."""
    q=np.atleast_2d(np.asarray(q,dtype=float))
    assert q.shape[1]==8 and np.all((q>0)&(q<1)) and 0<=perm<6
    x,dx=damp(q[:,0],1.65);y,dy=damp(q[:,1],1.85)
    e=np.empty((3,len(x)));i=perm%3;h=(i+1+perm//3)%3
    e[i]=1;e[h]=x;e[3-i-h]=x*y
    a,da=damp(q[:,2],1.3);b,db=damp(q[:,3],1.2)
    r,s=(a*b,a) if swap else (a,a*b)
    def angle(z,up,S):
        if up:return np.exp(np.log(2)*z),np.log(2)
        return damp(z,1.7,S)
    L=lambda i:2*np.log(e[i]/(x*y))
    t,dt=angle(q[:,4],up_t,L(0))
    u,du=angle(q[:,5],up_u,L(1) if not j else (0 if j==1 else 1.5))
    return np.column_stack([e.T,r,s,t,u,2*np.pi*q[:,6:]]),dx*dy*da*db*dt*du

def midpoint(k,idx):
    """Return little-endian midpoint coordinates without allocating a tensor grid."""
    assert 0<=k<=48
    n=1<<k
    return np.array([[(int(i)//n**d%n+.5)/n for d in range(8)] for i in idx])

def subblock(k,start,stop,j,perm,swap,up_t,up_u,ext=1):
    """A single summand range. Sum all labels and all 0 <= i < 2^(8k)."""
    assert 0<=start<stop<=1<<(8*k)
    q=midpoint(k,range(start,stop))
    xyz,w=block(q,j,perm,swap,up_t,up_u)
    vals=sample(j,xyz,2,True,ext,True)[:,:,4]
    return np.einsum('ijk,i->jk',vals,w)/float(1<<(8*k))

def joint(raw,j):
    """One random draw of all discrete labels. Return the full change of measure."""
    q=raw.copy()
    labels=[]
    p=np.ones(len(q))
    def pick(k,a):
        z=q[:,k]
        if a==6:
            idx=np.floor(6*z).astype(int);q[:,k]=6*z-idx
            p[:]/=6
        else:
            idx=(z>=1-a).astype(int)
            p[:]*=np.where(idx,a,1-a)
            q[:,k]=np.where(idx,(z-(1-a))/a,z/(1-a))
        labels.append(idx)
    pick(0,6);pick(3,.5);pick(4,.09);pick(5,.04 if j==2 else .09)
    xyz=np.empty((len(q),9));w=np.empty(len(q))
    for args in product(range(6),range(2),range(2),range(2)):
        idx=np.all(np.array(labels)==np.array(args)[:,None],axis=0)
        if np.any(idx):xyz[idx],w[idx]=block(q[idx],j,*args)
    return xyz,w/p

def check_volume(power=12):
    """Known integral of 1 in linear (x,y,r,s,t,u), including all permutations."""
    from scipy.stats import qmc
    out=[]
    for j in range(3):
        raw=qmc.Sobol(8,bits=48,seed=6742+j).random_base2(power)
        xyz,w=joint(raw,j)
        y=np.min(xyz[:,:3],axis=1)*np.prod(xyz[:,3:7],axis=1)*w
        out.append(float(y.mean()))
    return out
