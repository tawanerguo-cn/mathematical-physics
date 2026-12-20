"""Local three-particle cone checks and open-angle hard projections."""
from v20angtri import *
from v20angbulk import event
from v19insert import projection,moment,mp
from v19extend import extra
def hard(h,a,b):
    P=h+a+b
    return (2*h*P+a*a+b*b)/(a*b)
def compare(j,r,s,v,c,t):
    a,b=.75,.86
    e=np.array([1,a,b,r,s])
    xx=1+v*v+2*v*c if j else v*v
    yy=v*v if j else 1+v*v-2*v*c
    gate=lambda x:0 if x>=2 else (1 if x<1 else (2-x)**2*(2*x-1))
    L=gate(8*yy/min(1,xx))
    h=max(1,r*r,s*s)
    weight=gate(h)/(gate(h)+gate(h/r**2)+gate(h/s**2))
    weight*=30*L if j else 60*(1-L)*gate(v*v)/(gate(v*v)+gate(v**-2))
    approx=np.zeros((6,2))
    for theta in np.arange(4)*np.pi/2+.23:
        z=np.sqrt(t)*np.exp(1j*theta)
        w=(j*z)+z*v*complex(c,np.sqrt(1-c*c))
        y=np.array([0,1,0,z,w])
        m=abs(y[:,None]-y[None,:])**2
        m[2,:]=m[:,2]=1;m[2,2]=0
        raw=event(m*e[:,None]*e[None,:])[:,:2]
        approx+=weight*np.prod(e)**2*t**2*v**2*raw/4
    m=np.ones((5,5));np.fill_diagonal(m,0)
    for i,k,x0 in [(0,3,t),(0,4,t*xx),(1,3,1+t),(1,4,1+t*xx),(3,4,t*yy)]:m[i,k]=m[k,i]=x0
    perp=event(m*e[:,None]*e[None,:])[:,0]*weight*np.prod(e)**2*t**2*v**2
    approx[:,1]+=perp+(2*np.log(np.prod(e))-1)*approx[:,0]
    exact=np.zeros((6,2))
    P=1+r+s
    for u,select in [(P,1)]+[(P-t,2+8*(i+1))for i,t in enumerate([1,r,s])]+[(t,4+8*(i+1))for i,t in enumerate([1,r,s])]:
        q=evaluate(j,r,s,v,[c],select)[0]
        H,J,K=u*a,u*b,a*b
        Q=H+J+K
        W=6*H*J*K/((H+J)*(J+K)*(K+H))
        wt=(u*a*b)**2*W/Q**3
        def tree3(i,j,k):
            t0=hard(i,j,k)
            return np.array([t0,t0+(j+k)**2/(j*k)+t0*(2*np.log(u*a*b)-3*np.log(Q)+2*np.log(u*u/Q))])
        for sid,idx,row in [(slice(None,3),[0,1,3],tree3(H,J,K)+tree3(J,H,K)),
                             (slice(3,None),[2,3,4],tree3(K,H,J))]:
            x0=q[sid]
            exact[idx,0]+=x0[:,0]*wt*row[0]
            exact[idx,1]+=wt*(row[0]*x0[:,1]+row[1]*x0[:,0])
    return approx,exact,np.max(abs(approx-exact),axis=0)/np.max(abs(exact),axis=0)
def project(z,table):
    # hard moments through b^1, times L_i^(2b) before differentiation.
    with mp.workdps(38):
        def at(b):
            m=moment(b,80,extra) if z=='C' else projection(mp.mpf(z),-b)
            return [m(ef) for ef in extra]
        x=at(mp.mpf(0));y=at(mp.mpc(0,'1e-7'))
        p=[float(v.real) for v in x];q=[float(v.imag*1e7) for v in y]
    v=np.zeros((5,2))
    for i,ids in enumerate(([0,1,3],[2,3,4])):
        t=table[i*3:i*3+3]
        y=t*p[i];y[:,1]+=t[:,0]*q[i]
        v[ids]+=(2 if not i else 1)*y
    return v
def do():
    tests=[]
    for j,r,s,v,c in [(0,.37,.61,.63,.55),(0,.92,.15,.89,-.34),(1,.33,.27,.21,-.07),(1,.15,.8,.28,.38)]:
        for t in [.0002,.00002,.000002]:
            a,b,err=compare(j,r,s,v,c,t)
            print(j,t,err,flush=True)
            tests.append(dict(j=j,r=r,s=s,v=v,c=c,t=t,full=a.tolist(),expected=b.tolist(),scaled=err.tolist()))
    data=json.loads((root/'results/v20angtri.json').read_text(encoding='utf8'))
    high,prev=[np.array(t['sum']) for t in data['orders'][-1:-3:-1]]
    points={}
    for x in json.loads((root/'results/v20angpoints.json').read_text(encoding='utf8'))['points']:
        y,z=project(x,high),project(x,prev)
        w=np.array([64/27,16/3,12,40/9,10])
        points[x]=dict(values=y.tolist(),previous=z.tolist(),SU3=(w@y).tolist(),SU3_change=(w@(y-z)).tolist())
    return dict(scope='Triple t=0 face less double flag. First column simple pole, second finite projection. Not a full coefficient.',tests=tests,points=points)
if __name__=='__main__':
    (root/'results/v20angtri_check.json').write_text(json.dumps(do(),indent=1)+'\n',encoding='utf8')
