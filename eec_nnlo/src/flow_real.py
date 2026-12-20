"""Angular transport of primary RR and both correlated antennae.
Here H means the unintegrated remainder only, with marked g and K.
"""
from angle_flow_boundary import inv
from angle_flow import norm,sq,unit,axes,move,net,stats,ROOT
from primary_local import kin
from primary_sub import antenna
from flow_tensor import contracted
from itertools import combinations
from multiprocessing import Pool
import numpy as np,json,math,sys,time
def scalar(a,b):
    return np.einsum('bi,bi->b',a,b)

def spin(a,b,c,d,u,n,g=None):
    # H(-g)-H(nn) with n purely spatial by the Ward identity.
    # n = 2 sqrt(E3 E4)/(E3+E4) unit(v3-v4).
    A=inv(a,c)+inv(a,d);B=inv(b,c)+inv(b,d)
    U=np.ones_like(A)
    if g is None:
        X=Y=C=t=0*A
    else:
        X=inv(a,g);Y=inv(b,g);C=inv(g,c)+inv(g,d);t=-scalar(n,g)
    raw=np.array([inv(a,b)/2,X/2,Y/2,A/2,B/2,C/2,u,U])
    H=[-scalar(n,a),-scalar(n,b),t,-scalar(n,c+d)]
    h,D=contracted('B' if g is None else 'P',raw,H,sq(n))
    return h-D

def transport(p,pair,z,power):
    i,j=pair
    x,y,ct,st=axes(p,i,j)
    o=z*ct/((1-z)*st)
    r=np.sqrt(np.sqrt(o))
    q,J=move(p,i,j,x,y,r)
    N=norm(p[:,i])*np.sqrt(ct/r**2+st*r**2)/norm(q[:,i])
    a=power
    rho=math.factorial(2*a-1)/math.factorial(a-1)**2*(o/(1+o)**2)**a
    w=J*rho*2*norm(q[:,i])*norm(q[:,j])/(z*(1-z))
    def T(g):
        return (g+((1/r-1)*scalar(g,x))[:,None]*x+((r-1)*scalar(g,y))[:,None]*y)/N[:,None]
    return q,w,N,T

def polarization(c,d,u0,az,T,D=1):
    h=norm(c);k=norm(d)
    if az is None:
        delta=unit(c)-unit(d)
        u=sq(delta)*h*k
        m=unit(delta)
        ratio=u/u0
    else:
        u=np.zeros_like(h)
        v=T(az)
        l=unit(c)
        delta=v-scalar(l,v)[:,None]*l
        ratio=sq(delta)/D**2
        m=unit(delta)
    return u,ratio,(2*np.sqrt(h*k)/(h+k))[:,None]*m

def view(p,z,power):
    for i,j in combinations(range(len(p[0])),2):
        if (i,j)==(2,3):continue
        yield transport(p,(i,j),z,power)

def full(p,z,u0,az,power,project=None):
    value=logs=0
    for q,w,N,T in view(p,z,power):
        a,b,c,d,g=q.transpose(1,0,2)
        u,U,n=polarization(c,d,u0,az,T)
        v=w/U*3/32*spin(a,b,c,d,u,n,g)
        if project is not None:v=project(v,u)
        value+=v
        if az is not None:logs+=v*np.log(U)
    return value,logs

def gsub(a,b,c,d,g,z,u0,az,power,project=None):
    ag,bg,ab=inv(a,g),inv(b,g),inv(a,b)
    S=ag+bg+ab
    x=ag/S
    bt=b/(1-x)[:,None]
    at=a+g+(b-bt)
    p=np.stack([at,bt,c,d],axis=1)
    L=ab/S;J=(1-x)**2/L
    value=logs=0
    for q,w,N,T in view(p,z,power):
        h,k,r,l=q.transpose(1,0,2)
        lg=T(g)
        j=norm(g)/(N**3*norm(lg))
        s=inv(h,k)
        A=inv(h,lg)/s;B=inv(k,lg)/s
        D=L+A+B
        X=A/(L+A);Y=B/D*(L/(L+A))
        jp=L*D/(L+A)**2
        u,U,n=polarization(r,l,u0,az,T)
        v=w*j/D**3*jp/J*antenna(X,Y)/s*Y/(X+Y)/U*3/16*spin(h,k,r,l,u,n)
        if project is not None:v=project(v,u)
        value+=v
        if az is not None:logs+=v*np.log(U)
    return value,logs

def ksub(a,b,c,d,g,z,u0,az,power,project=None):
    ak,bk,ab=inv(a,c)+inv(a,d),inv(b,c)+inv(b,d),inv(a,b)
    S=ak+bk+ab+u0
    bx=(ab+bk)/S
    bt=b/bx[:,None]
    at=a+c+d+(b-bt)
    p=np.stack([at,bt,g],axis=1)
    ell=ab/S
    J=bx**2/ell
    f=(ak+bk+2*u0)/S
    t=.5*(f+np.sqrt(np.maximum(0.,f*f-4*u0/S)))
    L=ell/(1-u0/(S*t))
    value=logs=0
    for q,w,N,T in view(p,z,power):
        h,k,l=q.transpose(1,0,2)
        r=T(c);v=T(d)
        j=norm(c)*norm(d)/(N**6*norm(r)*norm(v))
        s=inv(h,k)
        A=(inv(h,r)+inv(h,v))/s;B=(inv(k,r)+inv(k,v))/s
        m=inv(r,v)/s if az is None else np.zeros_like(s)
        b0=A+B
        t0=.5*(b0+np.sqrt(np.maximum(0.,b0*b0-4*m)))
        D=L+t0
        # ell'=1-(A+B)/D+m/D^2, beta=ell'/(1-B/D)
        dm=D-B
        lp=L*(D-m/t0)/D**2
        beta=lp*D/dm
        X=(A-m/D)/dm;Y=beta*B/D+m/D**2
        jp=beta**2/lp
        r=r/D[:,None];v=v/D[:,None]
        u,U,n=polarization(r,v,u0,az,T,D)
        bnew=beta[:,None]*k
        anew=h+X[:,None]*k-r-v
        fac=w*j/D**5*jp/J*antenna(inv(h,l),inv(k,l))/s*Y/(X+Y)/U
        # spin with arbitrary outer invariant s: H for B has degree zero
        V=fac*3/16*spin(anew,bnew,r,v,u,n)
        if project is not None:V=project(V,u)
        value+=V
        if az is not None:logs+=V*np.log(U)
    return value,logs

def local5(v,lam,z,power=3,parts=False,project=None):
    _,p,_,S,u,_,_=kin(v,lam)
    p=p[:,:,1:]
    a,b,c,d,g=p.transpose(1,0,2)
    if np.isscalar(lam) and lam==0.:
        az=np.stack([np.cos(2*np.pi*v[:,6]),np.sin(2*np.pi*v[:,6]),np.zeros(len(v))],axis=1)
    else:az=None
    j=v[:,0]*(1-lam)**2*S*v[:,2]
    r=full(p,z,u,az,power,project)
    h=gsub(a,b,c,d,g,z,u,az,power,project)
    w=gsub(b,a,c,d,g,z,u,az,power,project)
    k=ksub(a,b,c,d,g,z,u,az,power,project)
    l=ksub(b,a,c,d,g,z,u,az,power,project)
    if project is not None:
        assert az is None and not parts
        return j[:,None]*(r[0]-h[0]-w[0]-k[0]-l[0])
    def row(i):
        terms=[j*x for x in [r[i],h[i]+w[i],k[i]+l[i]]]
        diff=terms[0]-terms[1]-terms[2]
        return np.column_stack(terms+[diff]) if parts else diff
    return row(0),row(1)
def integrand(v,z=.5,power=3):
    r=v[:,7]
    zero,logs=local5(v,0.,z,power)
    finite=local5(v,r*r,z,power)[0]
    delta=2/r*(finite-zero)
    comp=2*np.log(v[:,0])*zero+logs
    return np.column_stack([zero,2*delta/3,2*comp/3,2*(delta+comp)/3])
def job(args):
    z,seed,ex,power=args
    return net(lambda v:integrand(v,z,power),8,ex,seed)
def run(ex=12,reps=12,z=.5,tag='pilot',seed=539001):
    out=dict(z=z,seed=seed,power=ex,replicates=reps,columns=['F0','difference','logarithm','R'],profile='2+i%2')
    start=time.time()
    with Pool(6) as pool:
        res=[]
        for a in pool.imap(job,[(z,seed+i,ex,2+i%2) for i in range(reps)]):
            res.append(a)
            if len(res)%6:continue
            out.update(all=stats(res),a2=stats(res[::2]),a3=stats(res[1::2]))
            print(len(res),out['all']['mean'],out['all']['se'],time.time()-start,flush=True)
            (ROOT/('results/flow_real_'+tag+'.json')).write_text(json.dumps(out,allow_nan=False,indent=2)+'\n')
if __name__=='__main__':run(*[f(x) for f,x in zip((int,int,float,str,int),sys.argv[1:])])
