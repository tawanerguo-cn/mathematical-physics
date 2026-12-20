"""Independent real-nodal angular check of the K-sphere logarithms."""
from v20cms_sphere import *
from v20cms_exact import Angular,point
def direct(p,x):
    from singlet_eik import recoiled,soft
    from singlet_eik_tree import real,weight,Gs
    from singlet_eik_moment import C
    K=np.array([.48,.36,-.8]);p=np.array(p,dtype=float)
    q=recoiled(p,x,K)
    r=x*(1-x)**2/64
    a=r*real(q)*weight(q,C);b=r*soft(q)*Gs(p)*weight(p,C)
    got=sphere(p[None,:,:],x,prec=2,raw=K[None,:])[0]
    assert max(abs(got[[2,3]]-[a,b]))<1.e-11*(1+abs(a)+abs(b))
    return [a,b,float(got[2]),float(got[3])]
def ring(f,x,n):
    from v20sing_rrcircle import rule
    z=np.array([.24,.7,-.52]);z/=np.linalg.norm(z)
    y=np.cross(z,[1.,0.,0.]);y/=np.linalg.norm(y)
    w=np.cross(z,y)
    p=np.array(f.p,dtype=float)
    a=np.array([sum(float(t)*x**i for i,t in enumerate(r.coeffs()))for r,b in f.m])
    v=np.array([b for r,b in f.m],dtype=float)*x
    cuts=sorted([-1.,1.]+list((p[:,1:]@z)/p[:,0]))
    u,h=leg(n);q=np.concatenate([l+(r-l)*u for l,r in zip(cuts,cuts[1:])])
    wt=np.concatenate([(r-l)*h/2 for l,r in zip(cuts,cuts[1:])])
    s=np.sqrt(1-q*q)
    c=np.array([q[:,None]*z,s[:,None]*y,s[:,None]*w])
    F=-c@v.T;F[0]+=a
    phase,W=rule(F.transpose(1,2,0),.3723)
    K=c[0,:,None]+c[1,:,None]*np.cos(phase)[:,:,None]+c[2,:,None]*np.sin(phase)[:,:,None]
    points=np.tile(p,[K.shape[0]*K.shape[1],1,1])
    u=sphere(points,x,raw=K.reshape(-1,3))
    ans=(wt[:,None]*W).ravel()@u[:,[0,2,3]]
    return ans
def test():
    f=Angular(point());rep=[]
    p=np.array(f.p,dtype=float)
    for x in [.12,.37,.79]:
        raw=direct(p,x)
        ref=sphere(p[None,:,:],x,prec=2)[0]
        q=[]
        for n in [8,16,32]:
            z=ring(f,x,n);q.append(dict(order=n,result=z.tolist(),delta=float(max(abs(z-ref[[0,2,3]])))))
        rep.append(dict(x=x,raw=raw,projected=ref.tolist(),rings=q))
        print(x,ref,q[-1],flush=True)
    save('_check',rep)
if __name__=='__main__':
    guard();test()
