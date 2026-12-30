"""Pair q and 1-q on the mass face, enforcing the exact h->-h symmetry."""
from v20na_pilot import *
from types import FunctionType
import v20nasoft as so
@lru_cache(None)
def softshift(z,n=34):
    def use(z,q,h,t):
        ans=so.ps(z,q,h,t)
        S=(1-t)*(1-t*h*h*q*(1-q)/(z*(1-z)))
        ans[1]=ans[0]*np.log(S)
        return ans
    fn=so.ps_block
    block=FunctionType(fn.__code__,{**fn.__globals__,'ps':use},'block')
    cuts=sorted(set([0.,1-z,.5,1.]))
    x,w=grid(n,3)
    ans=np.zeros((2,4),dtype=np.longdouble)
    for a,b in zip(cuts,cuts[1:]):
        ans+=block(z,a+(b-a)*x,(b-a)*w,n,3)
    return np.asarray(ans[:,1:],float)
def rule_h(n,start,end,outer,op):
    _,m,b=hgrid(n,str(start**2),str(end**2),outer)
    m=m.copy()  # hgrid is cached and the order change is local to this rule.
    x=hgrid(n,str(start),str(end),outer)[0][:2*n]
    m[:,:2*n]*=np.array([2,1,.5])[:,None]
    j,w=grid(outer,1)
    y=np.exp((1-j)**op*np.log(end))
    m[2,2*n:]=-w*np.log(end)*op*(1-j)**(op-1)
    return np.r_[x,y],m,end
def pairpoints(z,nq,nt,qt):
    if z==.5:return points(z,nq,nt,qt)
    x,w=grid(nq,qt[0]);t,d=grid(nt,qt[1])
    cuts=sorted(set([0.,z,1-z,.5,1.]))
    q=np.concatenate([a+(b-a)*x for a,b in zip(cuts,cuts[1:])])
    g=np.concatenate([(b-a)*w for a,b in zip(cuts,cuts[1:])])
    return np.repeat(q,nt),np.tile(t,len(q)),(g[:,None]*d).ravel()

def evaluate(z,nq,nt,nl,ng,qt=(-1,-2),lp=-3,ap=1,nh=2,outer=14,low=.003,high=.053,op=1.4,check=False):
    q,t,w=pairpoints(z,nq,nt,qt)
    r=angular(ng,ap)
    l,dl=grid(nl,lp)
    u,W,b=rule_h(nh,low,high,outer,op)
    st=perf_counter();rows=[]
    for sec in np.array_split(np.arange(len(q)),max(1,len(q)//40)):
        k=q[sec,None];x=t[sec,None];E=1-z
        xmax=np.minimum(E/k,z/(1-k))
        h0=np.minimum(xmax,np.minimum(E/(1-k),z/k))*b
        h=h0*(u/b)
        j=np.log(xmax/h0)/(-np.log(b))
        h[:,2*nh:]=xmax*(u[2*nh:]**j)
        L=np.log(k*(1-k)/(E*z)*(h0*x)**2)
        Q=sampled(z,k,h,x,r)
        vals=rings(z,k[...,None],h[:,:,None],x[...,None],l,rule=r)
        bad=(~np.isfinite(vals))|(abs(vals)>550)
        # Re-evaluate large endpoint cancellations in binary128 arithmetic.
        tiny=h[:,:,None]**2*np.minimum(k[:,:,None],1-k[:,:,None])*l
        bad|=tiny<6.e-12
        if check:bad[:,:2*nh]=True
        if np.any(bad):
            i,jj,m=np.where(bad)
            vals[i,jj,m]=rings(z,k[i,0],h[i,jj],x[i,0],l[m],quad=True,rule=r)
        if not np.isfinite(vals).all():raise ArithmeticError("nonfinite angular average")
        core=np.sum((vals-Q[:,:,None])*(dl/l),axis=-1)
        core[:,2*nh:]*=j
        rows.append((shifted(core,W,L[:,0]),np.max(abs(vals)),int(np.sum(bad))))

    raw=np.vstack([a[0]for a in rows]);pole,shift=softshift(z)
    val=np.asarray(w@raw,float)
    return dict(z=z,order=[nq,nt,nl,ng,nh,outer],settings=[qt,lp,ap,low,high,op,check],
                seconds=perf_counter()-st,peak=max(r[1]for r in rows),retried=sum(r[2]for r in rows),
                pole=pole.tolist(),finite=(val+shift).tolist(),core=val.tolist(),shift=shift.tolist())
if __name__=='__main__':
 for s in sys.argv[1:]:
    if s=='alt':
        v=evaluate(.5,12,14,13,18,qt=(-2,-1),lp=-4,low=.0028,high=.019,outer=18,op=1.3)
        print(v,flush=True)
        (ROOT/'results/v20na_refine_alt.json').write_text(json.dumps(v,indent=1)+'\n',encoding='utf8')
        continue
    n=int(s)
    v=evaluate(.5,n,n,n,n+2,**(dict(low=.004,high=.047,outer=18,op=1.7) if n==14 else {}))
    print(v,flush=True)
    (ROOT/f'results/v20na_refine_{n}.json').write_text(json.dumps(v,indent=1)+'\n',encoding='utf8')
