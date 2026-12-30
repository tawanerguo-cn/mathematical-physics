"""Single-emission lift in the box convention. Diagnostics, not NNLO cross sections."""
from v13tree import *
import json
def obs(s):
    x=s.sum(axis=1)
    z=s/np.outer(x,x)
    return np.array([1,1.5*np.sum(s*(1-z)),np.sum(s*(1-z)*z**2)],R)
def mapped(s,i,j,k):
    l,m=[v for v in range(5) if v not in (i,j,k)]
    H=s[i,j]+s[i,k]+s[j,k]
    y=s[i,j]/H
    x=s[i,k]/(s[i,k]+s[j,k])
    t=np.zeros((4,4),R)
    t[0,1]=H;t[2,3]=s[l,m]
    for h,q in enumerate((l,m),2):
        t[1,h]=s[k,q]/(1-y)
        t[0,h]=s[i,q]+s[j,q]-y*t[1,h]
    t=t+t.T
    return t,x,y,H
def bump(alpha,H):
    l=np.log(alpha)
    return np.array([1,1,0])*(l*l+np.pi**2/6)+np.array([-1.5,-11/6,2/3])*(alpha-l-np.log(H))
def kernel(x,y):
    X=x*(1-x)
    d=1/(1-x*(1-y))+1/(1-(1-x)*(1-y))
    return np.array([d-1.5,d-2+X,1-2*X],R)
def ct(s,mode=1):
    f,a=four()
    val=np.zeros((5,3),R);count=0
    for i,j in combinations(range(5),2):
        for k in range(5):
            if k in (i,j):continue
            t,x,y,H=mapped(s,i,j,k)
            alpha=min(t[l,m]for l,m in pairs)
            assert alpha>0
            if mode and y>=alpha:continue
            count+=1
            q,g=np.einsum('rcuv,uv->rc',a,f(t))
            u=kernel(x,y)
            if mode==1:u+=bump(alpha,H)*2*y*(1-y/alpha)/((1-y)*alpha)
            v=2*(u[0]*q+u[1]*g)
            v[3:]+=2*u[2]*g[1:3]
            val+=np.outer(v,obs(t))/s[i,j]
    return val,count
def sample():
    v=np.array([[2,1,2],[1,-2,2],[-1,3,-2],[-2,-2,-2]],R)
    p=np.column_stack([np.sqrt((v*v).sum(axis=1)),v])
    return p/p[:,0].sum()
def split(p,x,y,phi):
    # Inverse final-final mapping using P,k. Build two orthogonal transverse unit vectors.
    P,K,*rest=p
    def dot(a,b):return a[0]*b[0]-a[1:]@b[1:]
    h=dot(P,K)
    def trans(v):
        v=v-(P*dot(K,v)+K*dot(P,v))/h
        return v
    def best(vs):
        v=min(vs,key=lambda u:dot(u,u))
        return v/np.sqrt(-dot(v,v))
    axes=[trans(v)for v in np.eye(4,dtype=R)[1:]]
    d=best(axes);e=best([v+d*dot(d,v) for v in axes])
    assert abs(dot(e,d))+abs(dot(e,P))+abs(dot(e,K))<1e-13
    dt=np.sqrt(2*h*y*x*(1-x))*(d*np.cos(phi)+e*np.sin(phi))
    out=np.array([x*P+(1-x)*y*K+dt,(1-x)*P+x*y*K-dt,(1-y)*K,*rest])
    assert max(abs(dot(v,v)) for v in out)<1e-14 and max(abs(out.sum(0)-p.sum(0)))<1e-14
    return out
def inv(p):
    n=p[:,1:]/p[:,0,None]
    return ((n[:,None]-n[None,:])**2).sum(axis=2)*np.outer(p[:,0],p[:,0])
def case(tag,r):
    f=five()
    p=sample()
    x,y={'coll':(.38,r),'soft':(1-2*r,r),'joint':(1-r,r*r)}[tag]
    pairs0=[]
    for a in range(4):
        s=inv(split(p,R(x),R(y),R(.33)+a*np.arccos(R(-1))/2))
        b=f(s).sum(axis=1)
        w=np.outer(b,obs(s))
        v,n=ct(s)
        alt=ct(s,mode=0)[0] if tag=='coll' else v
        pairs0.append(np.array([w,v,alt]))
    u,v,t=np.mean(pairs0,axis=0)
    err=lambda a,c:np.abs((a-c)/a)
    return dict(max_scaled=float(np.max(err(u,v))),relative=err(u,v).astype(float).tolist(),single_phi_max=float(np.max(err(*pairs0[0][:2]))),unrestricted_max=float(np.max(err(u,t))) if tag=='coll' else None,rr=u.astype(float).tolist(),lift=v.astype(float).tolist())
def run():
    out={}
    for tag in ('coll','soft','joint'):
        out[tag]={}
        for r in (1.e-3,1.e-5,1.e-7):
            row=case(tag,R(str(r)));out[tag][str(r)]=row
            print(tag,r,row['max_scaled'],row['single_phi_max'],row['unrestricted_max'],flush=True)
    return dict(colors=cols,tests=['constant (local only)','6z(1-z)','2z^3(1-z)'],note='Symmetric 120/12 normalization. Mean over four azimuths before comparing. joint is one soft-collinear emission.',points=out)
if __name__=='__main__':
    (root/'results/v13local.json').write_text(json.dumps(run(),indent=1)+'\n')
