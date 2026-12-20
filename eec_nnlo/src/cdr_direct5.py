"""Independent fixed-angle direct integration at D=6, no invariant tensor reduction.
Uses physical phase-space boosts and explicit angular components on S^4.
"""
from cdr_project5 import *
import numpy as np
from scipy.special import betaincinv,beta
from scipy.stats import qmc
def boost(p,K):
    # send a vector from the rest frame of K to its specified frame
    t=K[:,0];v=K[:,1:]
    mass=np.sqrt(t*t-np.sum(v*v,axis=1))
    s=np.sum(v*p[:,1:],axis=1)
    e=(t*p[:,0]+s)/mass
    return np.column_stack([e,p[:,1:]+(v*((p[:,0]+s/(mass+t))/mass)[:,None])])
def sphere(x):
    # Surface measure on S^4
    r=np.ones(len(x));q=[]
    for j in range(3):
        h=(4-j)/2
        c=2*betaincinv(h,h,x[:,j])-1
        q.append(r*c)
        r=r*np.sqrt(1-c*c)
    return np.column_stack([*q,r*np.cos(2*np.pi*x[:,3]),r*np.sin(2*np.pi*x[:,3])])
def events(X,z):
    x=betaincinv(5,9,X[:,0]);v=betaincinv(5,4,X[:,1]);w=betaincinv(4,2,X[:,2])
    y=(1-x)*v/(1-z*x)
    a=.5*x[:,None]*np.array([1,1,0,0,0,0.])
    b=.5*y[:,None]*np.array([1,1-2*z,2*np.sqrt(z*(1-z)),0.,0.,0.])
    K=np.array([1.,0,0,0,0,0])-a-b
    c=boost((np.sqrt((1-x)*(1-v))*w/2)[:,None]*np.column_stack([np.ones(len(X)),sphere(X[:,3:7])]),K)
    d=boost((np.sqrt((1-x)*(1-v)*(1-w))/2)[:,None]*np.column_stack([np.ones(len(X)),sphere(X[:,7:])]),K-c)
    e=K-c-d
    p=np.stack([a,b,c,d,e],axis=1)
    s=2*(p@np.diag([1,-1,-1,-1,-1,-1])@p.transpose(0,2,1))
    assert np.max(abs(np.diagonal(s,axis1=1,axis2=2)))<5.e-12
    return np.stack([s[:,i,j] for i,j in edges]), (1-z*x)**-5
def prepare(families):
    # Direct evaluation of unsymmetrized polynomials over all 10 pair relabelings.
    # The unmeasured labels are fixed in their original order.
    pp=[];names=[]
    for fam in families:
        for name,P in zip(labels[fam],make(fam,6),strict=True):
            q=defaultdict(F)
            for i,j in edges:
                ids=[i,j]+[k for k in range(5) if k not in (i,j)]
                idx=tuple(edges.index(tuple(sorted((ids[a],ids[b])))) for a,b in edges)
                for m,c in P.to_dict().items():
                    q[tuple(int(m[k]) for k in idx)]+=c
            pp.append(q);names.append(fam+'_'+name)
    keys=sorted(set().union(*pp))
    mat=np.array([[float(rat(p.get(m,F(0)))) for m in keys] for p in pp])
    return names,mat,[[i for i,u in enumerate(m) for j in range(u)] for m in keys]
def run(families,z=.5,m=14,repeats=12):
    mp.dps=50
    names,mat,ex=prepare(families)
    pr=Projection(6)
    ref=np.array([float(pr.value(rows(load(t[0]),t[2:],F(2)),z)) for t in names])
    data=[]
    for i in range(repeats):
        sample=qmc.Sobol(11,seed=90351+i).random_base2(m)
        vals=[]
        for part in np.array_split(sample,2**max(0,m-12)):
            s,w=events(part,z)
            vals.append(mat@np.array([np.mean(w*prod(s[i] for i in row)) for row in ex]))
        data.append(np.mean(vals,axis=0)*float(pr.factor(z)))
    est=np.mean(data,axis=0);se=np.std(data,axis=0,ddof=1)/np.sqrt(repeats)
    print('D=6 J=1 no MS multiplier, seed=90351+i')
    out=[]
    for i,name in enumerate(names):
        u=(est[i]-ref[i])/se[i] if se[i]>0 else None
        print(name,ref[i],est[i],se[i],u)
        out.append(dict(term=name,reference=ref[i],estimate=est[i],se=se[i],pull=u,samples=np.array(data)[:,i].tolist()))
    return dict(power=m,scrambles=repeats,seed=90351,z=z,D=6,J=1,records=out)
if __name__=='__main__':
    families=sys.argv[1] if len(sys.argv)>1 else 'iqsg'
    data=[run(families,z) for z in (.1,.5,.9)]
    (ROOT/('results/cdr_direct_'+families+'.json')).write_text(json.dumps(data,indent=2)+'\n')
