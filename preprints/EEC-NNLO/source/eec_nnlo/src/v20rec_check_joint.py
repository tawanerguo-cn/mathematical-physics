"""Independent projected spatial vectors for nested recoil poles."""
from v20rec_check import *
from v20rec_triple import triple_raw

def table(Z,tab,h,nv,na=6,nb=4,nw=4,nc=4):
    (v,a,b,w,Ci,P),wt=grid(quad(nv,h,h-1),quad(na,2*h-3,h),quad(nb,h-1,h),
        quad(nw,h-.5,h-.5,True),quad(nc,h-.5,h-.5,True),quad(nc,h-1,h-1,True))
    wt*=a**3*b*(1-v)
    wt/=beta(2*h,h)*beta(h,h)**2*beta(h-.5,h-.5)**2*beta(h-1,h-1)
    l=1-a
    K=v+l*(1-v)
    W=v*b+l*(1-v)*(1-b)+2*np.sqrt(v*l*(1-v)*b*(1-b))*w
    d=a*(1-v)
    E=np.array([K,d+W,1-W])
    X=np.array([l,a*b,a*(1-b)])
    sig=X*(E-X)
    p0=np.sqrt(sig[0]);p1=(sig[2]-sig[1]-sig[0])/(2*p0)
    q1=np.sqrt(np.maximum(0,sig[1]-p1**2))
    origin=p0*Ci
    other=p1*Ci+q1*np.sqrt(1-Ci**2)*P
    Y=(1-2*Z)*X+Z*E-2*np.sqrt(Z*(1-Z))*np.array([origin,other,-origin-other])
    vec=[*X,*Y,W,K-W,d]
    @lru_cache(None)
    def average(terms):
        x=wt/a
        for f,m in zip(vec,terms):
            if m:x=x*f**m
        return x.reshape(nv,-1).sum(axis=1)
    out=defaultdict(float)
    for (key,c,terms),k in tab.items():out[key,c]+=k*average(terms)
    return out

def check(h):
    from scipy.interpolate import BarycentricInterpolator
    ctx.prec=244
    name='joint'
    allT=read(groups[name])
    points=['0.1','0.5','0.9','C_parameter']
    answer=triple_raw(C(str(h))-1,load(name),140,points)
    res={}
    for i,data in allT.items():
        res[i]={}
        tab=setup(*data,h)
        nv=7
        v0,p0=quad(nv,h,h-1)
        nodes=np.linspace(.05,.95,5)
        val=[table(z,tab,h,nv)for z in nodes]
        zmat=np.linalg.inv(np.vander(nodes,increasing=True))
        V=np.array([[v[k] for k in val[0]]for v in val])/p0
        for n in [16,32,64]:
            t=quad(n,2*h-1,2*h-3)[0]
            v,p=quad(n,h,h-1)
            M=(p[None,:]/(1-v[None,:]*(1-t[:,None])))@BarycentricInterpolator(v0,np.eye(nv))(v)
            wi=V@M.T
            polys={k:zmat@wi[:,j,:] for j,k in enumerate(val[0])}
            res[i][n]={}
            for z in points:
                refs=outer(h,z,n,polys)
                res[i][n][z]=max(abs(u/float(answer[z][i,c].real.mid())-1)for c,u in refs.items())
            print(i,n,res[i][n],flush=True)
    (results/'v20rec_check_joint.json').write_text(json.dumps(dict(h=h,method='reconstructed transverse vectors',max_relative=res),indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':check(3.37)
