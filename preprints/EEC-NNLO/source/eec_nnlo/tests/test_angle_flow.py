"""Independent Jacobians, full spin, finite-mass approach and local IR scalings."""
import numpy as np
import json
from angle_flow import gauss,lo,dalitz,four,shift,push,unit,norm,sij,axes,move
from flow_real import kin,polarization,spin,local5,ROOT,inv,scalar
from primary_sub import p2,born

def frame(v):
    s=np.eye(3)[np.argmin(abs(v))]
    t=unit(np.cross(s,v))
    return np.array([v,t,np.cross(v,t)])
# Local coordinates: p2 direction and all independent three-momenta except p1,p2.
def decode(x,B):
    o=x[2:].reshape(-1,3)
    n=unit(B[0]+x[0]*B[1]+x[1]*B[2])
    H=-o.sum(axis=0)
    e=1-norm(o).sum()
    b=(e*e-H@H)/(2*(e-H@n))
    return np.vstack([H-b*n,b*n,o])
def encode(p,B):
    n=B@unit(p[1])
    return np.r_[n[1:]/n[0],p[2:].ravel()]
def density(p):
    r=p[2:]
    return norm(p[1])/(1-norm(r).sum()+r.sum(axis=0)@unit(p[1]))/np.prod(norm(r))
def jac(p,fun):
    q,J=fun(p)
    B=frame(unit(p[1]));C=frame(unit(q[1]))
    x=encode(p,B)
    def f(y):return encode(fun(decode(y,B))[0],C)
    h=2e-6
    G=np.array([(f(x+h*v)-f(x-h*v))/(2*h) for v in np.eye(len(x))])
    return abs(abs(np.linalg.det(G))*density(q)/density(p)/J-1)

def mapping(p,kind,ratio):
    # Plain transform or conditional lift of one or two massless particles.
    if kind==0:
        t,j=shift(p[None,:,:],0,2,ratio)
        return t[0],j[0]
    a,b=p[:2]
    rem,r=(p[2:4],p[4:]) if kind==1 else (p[4:],p[2:4])
    vec=a+b+r.sum(axis=0);E=norm(a)+norm(b)+norm(r).sum()
    S=E**2-vec@vec
    bt=unit(b)*(S/2)/(E-vec@unit(b))
    low=np.vstack([vec-bt,bt,rem])
    x,y,_,_=axes(low[None,:,:],1,2)
    L=np.eye(3)+(1/ratio-1)*np.outer(x,x)+(ratio-1)*np.outer(y,y)
    N=norm(low@L).sum()
    dst,J=shift(low[None,:,:],1,2,ratio)
    dst=dst[0]
    def radiation(a,b,r):
        s=inv(a,b)
        f=2*((norm(a)+norm(b))*norm(r).sum()-(a+b)@r.sum(axis=0))/s
        m=(norm(r).sum()**2-sum(r.sum(axis=0)**2))/s
        t=(f+np.sqrt(f**2-4*m))/2
        h=sum(inv(b,r))/s
        return t,(1-f+m)/(1-h)**2,(1-f+m)/(1-h)
    t,j,_=radiation(low[0],low[1],r)
    rr=r@L/N
    tp,_,_=radiation(dst[0],dst[1],rr)
    D=1-t+tp
    rr/=D
    _,jp,beta=radiation(dst[0],dst[1],rr)
    g=dst[1]*beta
    v=dst[0]+dst[1]-g-rr.sum(axis=0)
    u=np.vstack([v,g,dst[2:],rr] if kind==1 else [v,g,rr,dst[2:]])
    det=J[0]*jp/j/(N**(2*kind)*np.prod(norm(r@L)/norm(r))*D**(2*kind+1))
    return u,det

def run():
    rng=np.random.default_rng(73315)
    v=rng.uniform(.16,.84,(64,8))
    b,p,_,S,u,x,y=kin(v,v[:,7]**2)
    a,h,c,d,g=p[:,:,1:].transpose(1,0,2)
    u1,_,n=polarization(c,d,u,None,None)
    r=spin(a,h,c,d,u1,n,g)
    s=spin(b[:,0,1:],b[:,1,1:],c,d,u1,n)
    out={'P2_shift':np.max(abs(r*2/(p2(p,S,x,y,u)*u)-1)),
         'B_shift':np.max(abs(s*2/(born(b)*u)-1))}
    assert max(out.values())<2e-10
    out['jacobian']={}
    for kind in (0,1,2):
        err=max(jac(row[:,1:],lambda a:mapping(a,kind,r)) for row in p[:4] for r in [.88,1.16])
        out['jacobian'][str(kind)]=err
        assert err<5e-6,err
    out['LO']={}
    for z in [.01,.05,.1,.25,.5,.75,.9,.95,.99]:
        val=float(lo.stripped(z))
        a=gauss(z,112,3);w=gauss(z,200,3)
        out['LO'][str(z)]=dict(exact=val,n112=a,n200=w,relative=abs(w/val-1))
        assert abs(w/val-1)<1e-5
    for nn,pp in enumerate([dalitz(v[:,:2])[0],four(v[:,:5])[0],p[:,:,1:]],3):
        q,_=push(pp,0,2,.41,2)
        assert max(abs(norm(q).sum(1)-1))<1e-13 and np.max(abs(q.sum(1)))<1e-13
        assert max(abs(axes(q,0,2)[3]-.41))<1e-12
        a,J=shift(pp,0,2,1.35);r,H=shift(a,0,2,1/1.35)
        assert np.max(abs(pp-r))<1e-12 and max(abs(J*H-1))<1e-12
    a=local5(v,0.,.5,parts=True)[0]
    out['small_mass']=[]
    for l in [1e-4,1e-6,1e-8,1e-10]:
        d=local5(v,np.full(len(v),l),.5,parts=True)[0]
        out['small_mass'].append([l,np.max(abs(d-a)/(1+abs(a)))])
    assert out['small_mass'][-1][1]<.003
    out['IR']={}
    for j,key in [(0,'Ksoft'),(2,'gsoft'),(3,'gcollinear')]:
        vals=[]
        for l in [1e-3,1e-5,1e-7]:
            t=v.copy();t[:,j]=l
            a=local5(t,t[:,7]**2,.5,parts=True)[0]
            vals.append([l,np.median(abs(a[:,-1]/a[:,0]))])
        assert vals[-1][1]<.03*vals[0][1]
        out['IR'][key]=vals
    print(out)
    (ROOT/'results/angle_flow_checks.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
