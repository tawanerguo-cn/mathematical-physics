"""Compare rotated local GG with the unreduced 300-row Abelian trace."""
from v20puregg import lib,batch,qmc,np,ROOT,json
from math import sin,pi,sqrt,log
from abel5 import compute


def image(row,z):
    t,U,V,Z,phi,psi,p=row
    g=np.exp(2j*pi*phi)
    k=np.exp(2j*pi*psi)
    A,B=1-U,1-V
    E=1-U*V
    p0=sin(pi*p/2)**2
    dp=pi*sin(pi*p)/2
    M=(1-Z)/(1-z)
    H=z*M*E/Z
    v=np.array([sqrt(t),sqrt(1-t)*g])
    w=sqrt(1-Z)*v+sqrt(Z)*k*np.array([-sqrt(1-t),sqrt(t)*g])
    X,Y=np.stack([v,w]).T
    y=Y*sqrt(E)+X*sqrt(U*V)
    observed=np.stack([X,y],axis=1)*np.sqrt((M**np.array([p0,1-p0])-1)/Z)[:,None]
    momenta=np.array([[sqrt(A),0],[0,sqrt(B)],*observed,[sqrt(U),sqrt(V)]])
    s=abs(momenta[:,0,None]*momenta[None,:,1]-momenta[:,1,None]*momenta[None,:,0])**2
    assert abs(s.sum()/2/H-1)<2e-12
    assert abs(H*s[2,3]/(s[2].sum()*s[3].sum())-z)<2e-12
    uv=np.prod(abs(momenta[2:])**2)
    n=(A*B)**2*uv*compute(s[np.triu_indices(5,1)])/192
    a=abs(X)**2
    b=abs(y)**2
    D=a+b
    jac=E**2/(D[0]*D[1]**2*np.sum(a*b/D**2))
    u=np.clip((U*V/(1-z)-.2)/.64,0,1)
    low=1-u**2*(3-2*u)
    val=4*jac*low*1.5*dp*log(M)*n/(z*z*(1-z)*A*B*H**3)
    return val,log(uv/(H**3*U*V*t))


def run():
    rng=np.random.default_rng(939)
    record={}
    for z in (.25,.5,.75):
        x=rng.uniform(.1,.7,(12,7))
        x[:,3]*=z
        x[:,1:3]*=.55
        y=np.zeros((len(x),4))
        dll=lib()
        dll.angle(z)
        dll.local(len(x),x,y)
        ref=np.array([image(v,z)for v in x])
        diff=np.max(abs(y[:,:2]-ref)/(1+abs(ref)),axis=0)
        assert max(diff)<1e-7,(z,diff)
        cm=qmc.Sobol(7,scramble=True,seed=221).random_base2(10)
        a=batch(cm,1e-40,2,10,z)
        b=batch(cm,1e-40,2,26,z)
        c=batch(cm,1e-55,2,10,z)
        precision=(abs(a-b)/(1+abs(a))).max()
        endpoint=(abs(a-c)/(1+abs(a))).max()
        dll.face(len(x),x,y)
        collinear=max(abs(y[:,0]-y[:,1])/(1+abs(y[:,0])))
        assert precision<1e-5 and endpoint<1e-6 and collinear<1e-12
        record[str(z)]=dict(trace=diff.tolist(),long_double_vs_double=precision,endpoint=endpoint,
                            collinear=collinear)
        print(z,record[str(z)],flush=True)
    x=qmc.Sobol(7,scramble=True,seed=112).random_base2(10)
    a=batch(x,1e-40,3,7)
    b=batch(x,1e-40,3,3)
    record['masked_difference']=float(np.max(abs(a-b)/(1+abs(a))))
    assert record['masked_difference']<1e-5
    (ROOT/'results/v20puregg_check.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
