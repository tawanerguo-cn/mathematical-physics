"""Independent Gram, energy-weight, Jacobian and collinear checks."""
from v20cmmix_real import *
from v20mixspin import ref
def check(x):
    row=point(x,True)[0]
    A,B,D,N,C=row[:5];u,v,c,s=row[5:17].reshape(4,3)
    R=ref(np.r_[A,B,u,v,c,s])
    a=np.r_[np.sqrt(A),0,np.sqrt(u)];b=np.r_[0,np.sqrt(B),np.sqrt(v)*(c+1j*s)]
    mat=abs(np.outer(a,b)-np.outer(b,a))**2
    M=mat.sum()/2;E=mat.sum(1)
    z=M*mat/(E[:,None]*E)
    obs=3*np.sum(mat*(1-z))/(2*M)
    rho=u*v;reg=rho[0]*np.sqrt(rho[1]*rho[2])*mat[3,4]/D**3
    fac=np.array([2,2,2,1,1,1])
    L=row[18]+fac@np.log(x[:6])
    return [abs(R-N)/(1+abs(R)),abs(M-D),abs(obs-C),abs(L-np.log(reg))]
def run():
    x=qmc.Sobol(8,seed=91451).random_base2(8)*.84+.08
    res=np.max([check(t)for t in x[:12]],0)
    print('raw',res,flush=True)
    ap=[]
    for i in [4,5]:
        t=x.copy();t[:,i]=0
        a=point(t,True)
        l=t[:,9-i]
        r=a[:,19]*(1-l+l*l/2)
        ap.append(float(max(abs(a[:,17]-r)/(1+abs(r)))))
    print('AP',ap,flush=True)
    xx=qmc.Sobol(8,seed=40252).random_base2(10)
    d=batch(xx);h=batch(xx,prec=True)
    rel=np.max(abs(d-h)/(1+abs(h)),axis=(0,1))
    print('arithmetic',rel,flush=True)
    save('v20cmmix_local',dict(raw=res.tolist(),ap=ap,arithmetic=rel.tolist()))
    assert max(ap)<1e-10 and max(res)<1e-9
if __name__=='__main__':run()
