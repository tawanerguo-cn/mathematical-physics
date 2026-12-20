"""Tree times loop, direct azimuthal pole integration and polar quadrature.
No use of the cut relation inside direct()."""
from si3cut import sphere,qform,old,ROOT
from scipy.special import roots_legendre
from si3spectrum import points
import numpy as np
import json

def direct(x,y,z,n=16,degree=10):
    s=x*y*z;v=1-x-y+s
    # relative opening angle of gluons in the qq rest frame
    c=abs(1-2*v*s/((x-s)*(y-s)))
    knots=np.unique([-1,-c,0,c,1])
    h,w=roots_legendre(n)
    t=np.concatenate([((b-a)*h+a+b)/2 for a,b in zip(knots,knots[1:])])
    weights=np.concatenate([w*(b-a)/4 for a,b in zip(knots,knots[1:])])
    phi=(np.arange(degree)+.5)*np.pi/degree
    u=0*t
    def get(r):
        ct=np.broadcast_to(t[:,None],(len(t),len(r))).ravel()
        arc=np.broadcast_to(r[None,:],(len(t),len(r))).ravel()
        p,_=old.oriented(x+0*ct,y+0*ct,z+0*ct,v+0*ct,np.arccos(ct)/np.pi,arc/(2*np.pi),np.ones_like(ct),False)
        a,b,c,d=p.transpose(1,0,2)
        dot=lambda a,b:2*(a[:,0]*b[:,0]-(a[:,1:]*b[:,1:]).sum(axis=1))
        den=np.stack([dot(c,b),dot(d,b),dot(c,a)+dot(c,b)+s,dot(d,a)+dot(d,b)+s],axis=1)
        return p[:,[2,3,0,1]],den.reshape(len(t),len(r),4)
    p,D=get(phi)
    f=old.batch(p).reshape(D.shape[:2])
    N=f*D.prod(-1)
    C=np.cos(phi[:,None]*np.arange(degree)[None,:])/degree
    C[:,1:]*=2
    co=N@C
    p0,d0=get(np.array([0.,np.pi]))
    d0=d0.astype(np.longdouble)
    A=d0.mean(axis=1);B=(d0[:,0]-d0[:,1])/2
    h=np.sqrt(d0[:,0]*d0[:,1]);r=-B/(A+h)
    vals=np.zeros(len(t),dtype=np.longdouble)
    for i in range(4):
        q=1/h[:,i]
        for j in range(4):
            if i!=j:q=q/(A[:,j]-B[:,j]*A[:,i]/B[:,i])
        vals+=q*np.sum(co*(r[:,i,None]**np.arange(degree)),axis=1)
    return float(weights@vals),float(np.max(abs(co[:,9:]))/np.max(abs(co)))
def run():
    rows=[]
    for x,y,z in [(.51,.38,.4),(.41,.6,.7),(.8,.62,.94),(.15,.29,.3),(.71,.16,.2),(.65,.48,.8),(.6,.7,.9)]:
        r=(x+y+np.sqrt((x+y)**2-4*z*x*y))/2
        a=sphere(x,y,z)[0]*3
        b=qform(x,y,z)
        c=float(points(z,[(x/r,r)])[0])
        d,k=direct(x,y,z,28,12)
        e,l=direct(x,y,z,44,14)
        print(x,y,z,a,b,c,d,e,k,l,e-c,flush=True)
        rows.append(dict(x=x,y=y,z=z,orthogonal=a,complex_projector=b,scalar_matrix=c,
           direct28=d,direct44=e,azimuth_high_modes=[k,l],abs_difference=abs(e-c)))
    (ROOT/'results/si3verify.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
