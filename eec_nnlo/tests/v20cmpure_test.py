"""Checks of the C measurement, projected edges and complete moment."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20cmpure_conn import *
from v20cmpure_tri import angular,assemble
from v20cmpure_lower import exact,finite
from v20cmpure_exact import values
from v20pure import read
from itertools import combinations
def probe():
    y=np.random.default_rng(91371)
    X=np.hstack([y.dirichlet(np.ones(4),50)[:,:3]for _ in range(2)]+[y.random((50,2))*2*np.pi])
    a=local(X)
    u=X[:,:3];v=X[:,3:6]
    A=1-u.sum(1);B=1-v.sum(1)
    phi=np.exp(1j*np.column_stack([np.zeros(len(X)),X[:,6:]]))
    lam=np.stack([np.column_stack([np.sqrt(A),np.zeros(len(X)),np.sqrt(u)]),
              np.column_stack([np.zeros(len(X)),np.sqrt(B),np.sqrt(v)*phi])],axis=1)
    W=np.abs(lam[:,0,:,None]*lam[:,1,None,:]-lam[:,1,:,None]*lam[:,0,None,:])**2
    E=W.sum(1);H=E.sum(1)/2
    z=H[:,None,None]*W/(E[:,None,:]*E[:,:,None])
    C=(6*z*(1-z)*E[:,None,:]*E[:,:,None]/(4*H[:,None,None]**2)).sum((1,2))
    def gap(x,y):return float(np.max(abs(x-y)/(1+abs(y))))
    b=point(X,1)
    h=[]
    for i in range(3):
        Y=X.copy()
        Y[:,i]=Y[:,i+3]=0
        q=local(Y)
        g=(1+(A/(A+u[:,i]))**2+1+(B/(B+v[:,i]))**2-2)
        h.append(g*q[:,5]/2)
    def ladder(frac):
        ss=[]
        for n in range(1,6):
            for axes in combinations(range(6),n):
                Y=X.copy()
                Y[:,axes]*=frac
                Q=point(Y,1)
                ss.append((np.abs(Q[:,3])/(1+abs(Q[:,:3]).sum(1))).max())
        return float(max(ss))
    e=[gap(a[:,0],a[:,1]),gap(a[:,0],C),gap(a[:,3],a[:,4]),
       gap(H,a[:,2]),gap(a[:,5],b[:,0]),gap(sum(h),b[:,1])]
    assert max(e)<5e-13,e
    faces=[ladder(v)for v in (1.e-12,1.e-24)]
    assert faces[1]<1e-9 and faces[1]<faces[0]*1.e-4,faces
    return dict(measure=e[0],delta=e[1],spin_recursive=e[2],mass=e[3],raw=e[4],
        four_vs_soft=e[5],points=len(X),endpoint_sets=62,
        relative_endpoint_at_1em12_1em24=faces)
def precision():
    h={}
    for md,p,q in [(19,2.1,2.5),(22,1.75,2.),(23,1.7,2.35)]:
        x=qmc.Sobol(8,scramble=True,seed=70946).random_base2(10)
        r=read(f'v20cmpure_raw_{md}_{p}_{q}_'+{19:'19_11713',22:'19_19313',23:'20_25973'}[md])
        x=np.vstack([x,[t['spot']for t in r['replicas']]])
        a,b=[batch(x,md,p,q,t)for t in range(2)]
        peak=float(np.max(abs(a-b)/(1+abs(b))))
        gap=float(abs((a-b).sum(1).mean()))
        assert gap<1e-5,(md,gap,peak)
        h[md]=dict(scaled_max=peak,change_of_mean=gap,count=len(x))
    return h

def check():
    q=probe()
    print('phase space and spin',q,flush=True)
    exact_expr=exact()
    a,b=map(float,values())
    y=angular(64)
    angerr=np.abs(y-[a,a,b]).tolist()
    assert max(angerr)<2e-9
    r=assemble([a,b],'v20cmmix_four_18_32')
    e=max(abs(t)for t in r['after'][:-1])
    assert e<5.e-7 and abs(finite()-r['after'][-1])<1e-9
    print('triple',angerr,'pole residual',e,flush=True)
    prec=precision()
    print('precision',prec,flush=True)
    out=dict(local=q,triple_abs=angerr,numeric_poles=e,exact_finite=str(exact_expr),precision=prec)
    save('verify',out)
    return out
if __name__=='__main__':check()
