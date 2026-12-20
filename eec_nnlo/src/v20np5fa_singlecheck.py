"""Compare one-soft ray moments to explicit strongly ordered five-parton spins."""
from mpmath import mp
import numpy as np
from v20np5fa_single import hardray,integrate,routes,angular
from v20np5fa_raycheck import nodes
from v20np5fa_spin import evaluate,pack
from v20np5fa_kernels import save

def direct(R,n=124):
    t,g=nodes(n)
    t=(t+1)/2;g=g/2
    a=t**6;b=(1-t)**6
    l=float(mp.log(R.A))
    w=l*6*(t*(1-t))**5/(a+b)**2*g
    p=np.ones((n,5),complex)
    q=np.ones((n,5),complex)
    q[:,2]=.57+.46j
    q[:,3]=-.24-.71j
    e=np.full((n,5),1.e-76)
    if len(R.e)==3:e[:,2]=1e-38
    lab=list(range(len(R.e)-1))+[4]
    p[:,lab]=np.array(R.p,complex)
    q[:,lab]=np.array(R.q,complex)
    e[:,lab]=np.array(R.e,float)
    e[:,lab[R.m]]=float(R.V)*np.expm1(l*a/(a+b))
    e[:,lab[R.n]]=float(R.U)*np.expm1(l*b/(a+b))
    N=evaluate(pack(p,q,e),1)
    s=abs(p[:,0]*q[:,4]-p[:,4]*q[:,0])**2*e[:,0]*e[:,4]
    L=2*np.log(e[:,lab[1:-1]]).sum(1)-3*np.log(float(R.H))
    return np.dot(w,s*N),np.dot(w,s*N*L)

def run():
    with mp.workdps(116):
        z,r,u,t=map(mp.mpf,['.75','.27','.24','1.75'])
        origin=list(routes())
        todo=[next((c,k)for c,k in origin if c[5]==ty and c[6]==0 and c[0]==0 and c[1]==4)
              for ty in range(1,6)]
        todo+=[next((c,k)for c,k in origin if not c[5] and k==h and c[8]==h)for h in (1,2)]
        todo+=[next((c,k)for c,k in origin if c[5]==4 and c[6]and c[3]==4)]
        out=[]
        for j,(c,k)in enumerate(todo):
            for rr in ([r,mp.zero]if j==0 else [r]):
                R,_=hardray(z,c,k,rr,u,t)
                assert R is not None
                val=np.array(integrate(R),float)
                ref=np.array(direct(R))
                low=np.array(direct(R,84))
                err=max(abs(val-ref)/(1+abs(val)))
                out.append(dict(chart=c.tolist(),bit=k,r=float(rr),ray=val.tolist(),direct=ref.tolist(),
                                coarse=low.tolist(),difference=float(err)))
                print('single',c[:9],k,float(rr),val,ref,err,flush=True)
                assert err<1e-9
        save('singlecheck',dict(z=float(z),u=float(u),theta=float(t),profiles=out,
             routes=len(origin),scope='The two measured-energy moments before the angular differences.'))
if __name__=='__main__':run()
