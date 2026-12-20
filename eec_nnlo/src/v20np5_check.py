"""Reference comparisons for the non-flavour pair and fixed-angle bulk map."""
from v20np5 import check,root,read,np
from v20np5_moment import kernels,CUT
from scipy.integrate import quad_vec
import math,json

def direct_moments(tri,p,beta):
    def f(t):
        x=t*t/2;y=1-x;X=x*y
        W=math.exp(-beta)
        def rho(z):
            u=[z*z*tri[p]]+[q*v*v for k,q in enumerate(tri)if k!=p for v in (x,y)]
            M=max(u)
            G=lambda v:0 if not v or M>=2*v else (2-M/v)**2*(2*M/v-1)
            return (G(u[0])if p==3 else (G(tri[3]*x*x)+G(tri[3]*y*y))/2)/sum(map(G,u))
        F=rho(1)*np.array([1,2*math.log(X)])
        V=[rho(z)*math.exp(-CUT*r)/X*np.array([1,2*math.log(r)]) for z,r in [(x,y/x),(y,x/y)]]
        B=V[0]+V[1];D=V[0]*math.exp(-beta*x/y)+V[1]*math.exp(-beta*y/x)
        q=lambda w:F*(2/w-2+w)+[0,F[0]*w]
        P=F*(1/X-2+X)
        a=math.exp(-beta/x);b=math.exp(-beta/y)
        return 2*t*np.array([(q(y)+q(x))/2-B,P-B,W*B-(q(y)*a+q(x)*b)/2,
                             (B*W+D-P*(a+b))/2,(D-B*W)/2-(q(y)-q(x))*(b-a)/4])
    return quad_vec(f,0,1,epsabs=3.e-10,epsrel=3.e-10,limit=400)[0]

def moment_cases():
    rows=[]
    for q,p,b in [([1,.3,.1,1.2],0,.1),([1,.21,.3,.94],1,.4),
                  ([1,.2,.4,1.1],3,.2),([1,0,0,1.5],3,0.),
                  ([1.,0.,0.,1.],0,1.e-4),([1.,.2,.4,.9],1,2.)]:
        a=kernels(q,p,b);d=direct_moments(q,p,b)
        rows.append(dict(tri=q,p=p,beta=b,series=a.tolist(),direct=d.tolist(),
                         error=float(abs(a-d).max())))
    return rows

def local_cases():
    out=[];e=[1.,.76,.63,.41]
    for t,c,x in [(.42,-.3,.36),(.03,.11,.03),(.04,.21,.004),(0,.2,.25),(0,.2,.005)]:
        err=[]
        for m in [-1,0,1,2,3]:
            q=check(e,t,c,x,m);r=check(e,t,c,x,m,2)
            err.append(float(np.max(abs(q-r)/(1+abs(r)))))
        out.append(dict(E=e,t=t,c=c,x=x,by_removed=err))
    return out

def pressure():
    rows=[];e=[1.,.72,.65,.41]
    for v in (1.e-2,1.e-4,1.e-6,1.e-8):
        def axis(t,c):return sum(check(e,t,c,.19,m) for m in [-1,0,3])
        err=abs(.5*(axis(v,.3)+axis(v,-.3))-axis(0,.3)).max((0,2))
        z=[*e[:3],v*e[3]]
        def at(x):return check(z,.28,.25,x,-1)+check(z,.28,.25,x,3)
        soft=abs(at(.23)).max((0,2))
        joint=abs(at(v)).max((0,2))
        full=sum(check(e,.31,.02,v,m)for m in range(-1,4))
        reg=full[:,:,1]-2*math.log(v)*full[:,:,0]
        rows.append(dict(scale=v,axis=err.tolist(),soft=soft.tolist(),
                       joint=joint.tolist(),daughter_residual=np.max(abs(reg),axis=0).tolist()))
    return rows

def conditional_case():
    from v20np5_conditional import conditional
    from v20np5 import unit
    x=[.49,.33,.38,.72]
    a=conditional(.5,*x)
    def f(s):
        return 2*s*unit(.5,[[s*s,*x]],powers=[1]*5,wide=False)[0,:,2]
    b,e=quad_vec(f,0.,1.,epsabs=2e-8,epsrel=1e-9,limit=350,norm='max')
    return dict(x=x,series=a.tolist(),quadrature=b.tolist(),integrator_error=float(e),
                error=float(abs(a-b).max()))

def bulk_cases():
    from v20np5_bulk import event,cweight
    rows=[]
    def point(t,u):return [1.,.84,.77,.33,.26,t,u,1.1,2.5,.46]
    for j in range(3):
        pt=point(.17,.05)
        target=cweight(j,pt)[0]
        err=[]
        for orient in (0,1):
            a=event(j,pt,z=-1,orientation=orient,ext=1)[0]
            err.append(float(abs(a-target).max()))
        axes=[]
        for v in (1.e-3,1.e-5,1.e-7):
            xs=[point(.17,v),point(v,.05),point(v,v)]
            h=event(j,xs,ext=1)
            fixed=event(j,xs[2],which=4,ext=1)[0]
            quad=event(j,xs[2],which=4,ext=2)[0]
            entry=dict(scale=v,max_u=float(abs(h[0,0]-h[0,1]).max()),
                       max_t=float(abs(h[1,0]-h[1,2]).max()),
                       double_differences=h[:,4,:3].tolist(),
                       detector12_long=fixed[4,:3].tolist(),detector12_quad=quad[4,:3].tolist())
            if v==1.e-7:
                q=event(j,xs[2],ext=2)[0]
                entry['all_quad']=q[4,:3].tolist()
            axes.append(entry)
        rows.append(dict(chart='ABC'[j],point=pt,C_roundtrip=err,axes=axes))
        print('bulk',rows[-1]['chart'],err,axes[-1]['all_quad'],flush=True)
    return rows

def outlier():
    from v20np5 import unit,qmc
    r=read('v20np5_test')['replicas'][1]
    x=qmc.Sobol(5,seed=r['seed']).random_base2(r['n'])
    a=unit(.5,x,orient=r['orientation']).sum(1)
    j=int(np.argmax(abs(a[:,0,1]+16*a[:,0,0])))
    b=unit(.5,x[j:j+1],orient=r['orientation'],wide=True).sum(1)[0]
    return dict(seed=r['seed'],n=r['n'],index=j,node=x[j].tolist(),double=a[j].tolist(),
                extended=b.tolist(),normalised_error=float(np.max(abs(a[j]-b)/(1+abs(b)))))

def run():
    result=dict(local=local_cases(),soft=pressure(),moments=moment_cases(),conditional=conditional_case(),
                outlier=outlier(),bulk=bulk_cases())
    (root/'results/v20np5_check.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
    return result
if __name__=='__main__':run()
