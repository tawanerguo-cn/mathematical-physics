"""The C-parameter moment of each fixed-u real-minus-antenna contribution."""
from primary_fixed import *
from primary_fixed_mc import net,stats
from primary_sub import p2
import json
from multiprocessing import Pool

def weights(p):
    ans=np.zeros((len(p),3))
    for i in range(1,p.shape[1]):
        for j in range(i):
            a,b=p[:,i],p[:,j]
            d=dot(a,b)
            ans[:,int(i in [2,3])+int(j in [2,3])]+=6*d*(1-d/(2*a[:,0]*b[:,0]))
    return ans

def event(v,u):
    p,J,a=four(v,u)
    a=(*a,u)
    rho,b,t=v.T[4:7]
    x=rho*b/2;y=rho-x
    S=a[0]
    def rr(phi):
        r=five(p,a,x,y,phi)
        return p2(r,S,x,y,u)[:,None]*weights(r)
    V=born(p)[:,None]*weights(p)
    R=(rr(t)+rr((t+.5)%1))/2
    return np.column_stack([(J*rho/32)[:,None]*(S[:,None]*R-2*antenna(x,y)[:,None]*V),
                            (3*J/32)[:,None]*V])

def ps(v,u):
    z=v[:,5]
    val=mixed(np.column_stack([v[:,:2],v[:,:2],v[:,2:5]]),u,[z])[:,0,:]
    return val*(6*z*(1-z))[:,None]

def ss(v,u):
    from primary_sub_mc import point
    a=4*u/(1+u)**2
    t=v[:,7]
    z=a+(1-a)*t*(2-t)
    return point(v[:,:7],u,z)[:,0,:]*(6*z*(1-z)*2*(1-a)*(1-t))[:,None]

def prim(v,u):
    z=v[:,4]
    return adapted(v,u,z)*(6*z*(1-z))[:,None]

def work(i):
    u=.075
    return [net(lambda v:f(v,u),d,k,87412+i*10+j) for j,(f,d,k) in enumerate(
           [(event,7,16),(prim,5,17),(ps,6,16),(ss,8,15)])]

def run():
    with Pool(5) as p:r=p.map(work,range(12))
    e=stats([i[0] for i in r])
    t=stats([np.array(i[1:]).T.ravel() for i in r])
    d=stats([np.array(i[1:]).T.ravel()-i[0] for i in r])
    q=np.array(d['mean'])/np.array(d['se'])
    out=dict(columns=['R_PP','R_PS','R_SS','3B_PP/2','3B_PS/2','3B_SS/2'],
     R='RR-A, d/du at u=.075, 6z(1-z) integrated. no H.',event=e,projected=t,delta=d,pull=q.tolist())
    print(e['mean'],t['mean'],q)
    (ROOT/'results/primary_fixed_moment.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
