"""Tests for the independent ij direction transformation."""
from v20mixnine import *
from scipy.special import roots_legendre
from scipy.stats import qmc
def run(z):
    x=qmc.Sobol(7,seed=88861).random_base2(11)
    y=v20mixgg.batch(x,z,mode=10)[:,4]
    a=ijbatch(x,z,0)
    direct=np.max(abs(y-a)/(1+abs(y)))
    b=ijbatch(x,z,7);c=ijbatch(x,z,7,True)
    diff=np.max(abs(b-c)/(1+abs(c)))
    lo=ijbatch(x,z,1)
    h=2*np.arcsin(np.sqrt(z))/np.pi
    l=np.arctan(-x[:,3]/h);r=np.arctan((1-x[:,3])/h)
    s=l+x[:,2]*(r-l)
    w=x.copy();w[:,2]=x[:,3]+h*np.tan(s)
    exact=ijbatch(w,z,0)*(h*(r-l)/np.cos(s)**2)[:,None]
    polar=np.max(abs(lo-exact)/(1+abs(exact)))
    q,wq=roots_legendre(84)
    r=(1+q)/2
    i0=(np.r_[r**6-1,1-r**6],np.tile(3*r**5*wq,2))
    def integ(node,nodes,mode):
        t=np.tile(node,(len(nodes),1));t[:,5]=nodes
        return ijbatch(t,z,mode,True)
    idx=np.flatnonzero((abs(b[:,3])>1.e-4)&(abs(b[:,3])<5000))[:12]
    out=[]
    for nd in x[idx]:
        # Split the two finite pieces at each arc boundary, separately for f and f0.
        nd=nd.copy();nd[6]/=2
        nd[2]=nd[3]+h*np.tan(np.arctan(-nd[3]/h)+nd[2]*(np.arctan((1-nd[3])/h)-np.arctan(-nd[3]/h)))
        U,V,f,g=np.sin(np.pi*nd[:4]/2)**2
        p=2*np.pi*nd[6];q=np.cos(p);r=np.sin(p)
        bounds=[0.,1.,float(nd[6])]
        mapped=[0.,1.]
        for u,v in [(U,V),(0,0)]:
            j=2*np.sqrt(u*v);E=1-u*v;C=z*(1-j*np.sqrt(g*(1-g))*q)
            F=2*E*np.sqrt(g*(1-g)*f*(1-f))
            aa=C-E*(f+g-2*f*g);bb=F*q-C*j*np.sqrt(f*(1-f));cc=F*r
            if abs(aa)<np.hypot(bb,cc):
                theta=np.arctan2(cc,bb);cut=np.arccos(-aa/np.hypot(bb,cc))
                bounds.extend([((theta+s*cut)/(2*np.pi))%1 for s in (-1,1)])
            elif aa>=0:
                theta=np.arctan2(cc,bb);cut=np.pi
            else:continue
            for near in [0,p]:
                dx=np.angle(np.exp(1j*(near-theta)))
                if abs(dx)<cut:mapped.append((dx/cut+1)/2)
        bounds.sort()
        mapped=sorted(set(mapped))
        t,j=i0
        d=sum((b-a)/2*j@integ(nd,(b+a)/2+(b-a)*t/2,0)for a,b in zip(bounds,bounds[1:]))
        r=sum((b-a)/2*j@integ(nd,(b+a)/2+(b-a)*t/2,2)for a,b in zip(mapped,mapped[1:]))
        out.append(float(np.max(abs(d-r)/(1+abs(d)))))
    return dict(direct=direct,precision=diff,polar=polar,phase=out)
if __name__=='__main__':
    rows={}
    for z in (.01,.05,.1,.5):
        d=run(z);rows[str(z)]=d
        print(z,d,flush=True)
        assert d['direct']<1e-11 and max(d['precision'],d['polar'])<1e-8
    save(ROOT/'results/v20mixnine_ij.json',rows)
