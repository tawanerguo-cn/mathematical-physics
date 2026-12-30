"""Primary real square and corresponding four-quark virtual at fixed u.
Additional detectors PP denotes any two on the primary q, qbar, g system,
PS all cross pairs. Inputs du dz, CF^2 Tf nf stripped, sigma0, mu=Q.
"""
from primary_ss import five
from primary_sub import antenna,born,four,kin,_coeff,TAU
from abrr_tree import dot
from abrr_virt_mp import stable_remainder
from scipy.stats import qmc
import numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def tensor5(p5,u,x,y,S,trace_only=False):
    a,b,c,d,g=p5.transpose(1,0,2)
    K=c+d
    A,B,C=dot(a,K),dot(b,K),dot(g,K)
    X,Y=S*x,S*y
    prop=np.array([S,S,X,2*A+u,X+2*(A+C)+u,Y,2*B+u,Y+2*(B+C)+u])
    raw=np.array([S*(1-x-y)/2,X/2,Y/2,A,B,C,u*np.ones_like(S),np.ones_like(S)])
    den,mon,M=_coeff(4)
    pro=1/(prop[den[:,0]]*prop[den[:,1]]*prop[den[:,2]]*prop[den[:,3]])
    num=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    if trace_only:
        return (4/(3*u))*np.sum(pro*(M[::8]@num),axis=0)
    pol=M@num
    H=np.einsum('ij,ikj->kj',pro,pol.reshape(len(den),8,-1))
    q=rest(p5[:,[0,1,4]],K,u)
    T=(H[0]-H[1])[:,None,None]*np.eye(3)
    for t,(i,j) in enumerate(TAU):
        T-=H[t+2,:,None,None]*q[:,i,:,None]*q[:,j,None,:]
    return (T+T.transpose(0,2,1))/np.asarray(u).reshape(-1,1,1)

def rest(p,K,u):
    a=p[:,:,1:].copy()
    a[:,:,2]=(K[:,None,0]*p[:,:,3]-K[:,None,3]*p[:,:,0])/np.sqrt(u).reshape(-1,1)
    return a

def pol4(p4,u,hard=False):
    # Only xx,yy,zz,xz allowed by reflection in the production plane
    K=p4[:,2]+p4[:,3]
    E,k=K[:,0],K[:,3]
    N=len(E)
    T=np.zeros((N,3,3))
    sq=np.sqrt(u)
    values=[]
    for direction in [(1,1,0),(0,1,1),(1,2,1),(1,2,-1)]:
        a,b,c=np.array(direction)/np.linalg.norm(direction)
        q=p4.copy()
        q[:,2]=.5*np.stack([E+c*k,np.full(N,sq*a),np.full(N,sq*b),k+c*E],axis=1)
        q[:,3]=K-q[:,2]
        values.append(stable_remainder(q) if hard else born(q))
    U,V,M,D=values
    Y=1.5*(M+D)-U-V
    T[:,0,0],T[:,1,1],T[:,2,2]=2*U-Y,Y,2*V-Y
    T[:,0,2]=T[:,2,0]=1.5*(M-D)
    return T

def ring(p,K,u,T,z):
    # Integrate ordered cross pairs, both daughters on the cone.
    E,k=K[:,0],K[:,3]
    speed=k/E
    delta=u/E**2
    tr=T.trace(axis1=1,axis2=2)
    h=dot(p,K[:,None,:])/(2*p[:,:,0]*E[:,None])
    g=rest(p,K,u)
    ans=0.
    def prod(a,b):return np.einsum('bi,bij,bj->b',a,T,b)
    for i in range(p.shape[1]):
        X=2*p[:,i,0]
        t=h[:,i]-z
        R=np.sqrt(t*t+delta*z*(1-z))
        axis=g[:,i]*((np.sqrt(u)/E)/(X*R))[:,None]
        axis[:,2]+=z*speed/R
        m=t/R
        s2=delta*z*(1-z)/R**2
        d=speed*axis[:,2]
        w=-axis*d[:,None];w[:,2]+=speed
        w2=(w*w).sum(axis=1)
        l=1+m*d
        B=prod(axis,axis)
        Z=(m*m*(l*l+s2*w2/2)*B + 2*m*l*s2*prod(axis,w)
           +s2*(l*l/2+s2*w2/8)*(tr-B)+s2*s2*prod(w,w)/4)
        ans+=X*E/(2*R)*Z
    return ans

def base(v,u):
    vv=v.copy()
    r=np.sqrt(u)
    # flatten Born denominators
    E=(1+u-(1-r)**2*v[:,0])/2
    b=np.sqrt((E-r)*(E+r))/E
    y=np.arctanh(b)
    t=np.tanh(y*(2*v[:,1]-1))
    vv[:,1]=(1+t/b)/2
    p4,J,a=four(vv,u)
    K=p4[:,2]+p4[:,3]
    return p4,K,J*y*(1-t*t)/b,(*a,u)

def mixed(v,u,zs,hard=False):
    p,K,j,a=base(v,u)
    b4=pol4(p,u,hard)
    ps=np.array([ring(p[:,:2],K,u,b4,z) for z in zs])
    if hard:return (ps*j/16).T
    rho,b,angle=v.T[4:7]
    x=rho*b/2;y=rho-x
    S=a[0]
    def rr(phi):
        pp=five(p,a,x,y,phi)
        T=tensor5(pp,u,x,y,S)
        return np.array([ring(pp[:,[0,1,4]],K,u,T,z) for z in zs])
    raw=(rr(angle)+rr((angle+.5)%1))/2
    sub=(S*raw-2*antenna(x,y)*ps)*rho/32
    return np.stack([(sub*j).T,(3*ps*j/32).T],axis=-1)

def roots(c,d,w,z):
    # z=[w(1-v^2)]/[(1+c v)(1+d v)]
    a=w+z*c*d
    b=z*(c+d)
    h=z-w
    det=b*b-4*a*h
    r=np.sqrt(np.maximum(0.,det))
    t=-.5*(b+np.copysign(r,b))
    with np.errstate(divide='ignore',invalid='ignore'):
        for v in (t/a,h/t):
            idx=(det>0)&(v>0)&(v<1)
            if np.any(idx):
                value=v[idx]
                yield idx,value,(1+value*c[idx])*(1+value*d[idx])/r[idx]

def recoil(v,c,u):
    L=np.sqrt(u+(1-u)*v*v)
    T=(1-u)/(1+L)
    k=T*v
    E=1-T
    S=T*T*(1-v*v)
    q=np.sqrt((1-c)*(1+c))
    zero=np.zeros_like(q)
    p=np.stack([T-k*c,np.sqrt(S)*q,zero,T*c-k],axis=1)/2
    P=np.stack([T,zero,zero,-k],axis=1)
    K=np.stack([E,zero,zero,k],axis=1)
    H=np.stack([E,zero,zero,k],axis=1)/2
    H[:,2]=np.sqrt(u)/2
    return np.stack([p,P-p,H,K-H],axis=1),2*k*(2*v*T*T/L),(S,k,E,c,q,u)

def pp(v,u,z,hard=False,pair=True):
    c=v[:,0]*2-1
    # mapped pair with w=1 and cosines c,-c
    speed=np.sqrt((1-z)/(1-z*c*c))
    p,j,a=recoil(speed,c,u)
    j*=a[0]/(2*z)*(1-speed**2*c*c)**2/(2*speed*(1-c*c))
    T=pol4(p,u,hard).trace(axis1=1,axis2=2)/3
    B=j*T/16
    if hard:return B
    rho,b,t=v.T[1:4]
    x=rho*b/2;y=rho-x
    L=(1-rho)/(1-x);g=y/(1-x)
    norm=2*np.sqrt((1-c*c)*x*L*g)
    def real(phi):
        h=norm*np.cos(2*np.pi*phi)
        cc=[(-(L-x*g)*c+h)/(1-y),c,(-(g-x*L)*c-h)/rho]
        out=np.zeros(len(c))
        for i,l,w,R in [(0,1,(1-rho)/((1-y)*(1-x)),1-rho),
                        (0,2,x/((1-y)*rho),x),(1,2,y/((1-x)*rho),y)]:
            for idx,sp,fac in roots(cc[i],cc[l],w,z):
                p,j,a=recoil(sp,c[idx],u)
                S=a[0]
                r=five(p,a,x[idx],y[idx],phi[idx])
                out[idx]+=j*fac*S*(S*R[idx]/(2*z))*tensor5(r,u,x[idx],y[idx],S,True)/32
        return out
    A=real(t)
    if pair:A=(A+real((t+.5)%1))/2
    return np.stack([rho*(A-antenna(x,y)*B),1.5*B],axis=-1)

def trace5(A,B,C,S,u,x,y):
    X,Y=S*x,S*y
    prop=np.array([S,S,X,2*A+u,X+2*(A+C)+u,Y,2*B+u,Y+2*(B+C)+u])
    raw=np.array([S*(1-x-y)/2,X/2,Y/2,A,B,C,u*np.ones_like(S),np.ones_like(S)])
    den,mon,M=_coeff(4)
    pro=1/(prop[den[:,0]]*prop[den[:,1]]*prop[den[:,2]]*prop[den[:,3]])
    num=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    return (4/(3*u))*np.sum(pro*(M[::8]@num),axis=0)

def cyl(v,u,z,details=False):
    # Delta integration on unit future hyperboloid of q in the primary rest frame
    eta,rho,b,t=v.T[:4]
    m=2*eta-1
    sech2=4*eta*(1-eta)
    x=rho*b/2;y=rho-x
    gc=1/np.sqrt(z*sech2)
    h=np.sqrt((1-z)/z)*np.cos(2*np.pi*t)
    def geom(g):
        r=1/g
        L=np.sqrt(1-(1-u)*r*r)
        T=(1-u)/(1+L)
        s=T*r
        return s,2*T**3*r**4/(L*z*z*sech2)
    def tree():
        s,J=geom(gc); S=s*s
        A=s*(gc*(1-m)-s)+u
        B=s*(gc*(1+m)-s)+u
        F=(A*B-u)*(A**-2+B**-2)+2*(1+u)*S/(A*B)
        return J*S/(2*z)*(2/(3*u))*F
    V=tree()
    f=[1-y,1-x,rho]
    terms=[]
    for i,j,k,R in [(0,1,2,1-rho),(2,1,0,y),(0,2,1,x)]:
        w=R/(f[i]*f[j])
        # 1-w without cancellation
        ow=[x*y, x*(1-rho), y*(1-rho)][len(terms)]/(f[i]*f[j])
        def real(sign):
            g=(gc+sign*np.sqrt(ow)*h)/np.sqrt(w)
            s,J=geom(g);S=s*s
            D=[None]*3
            D[i]=f[i]*np.sqrt(w)*gc*(1-m)
            D[j]=f[j]*np.sqrt(w)*gc*(1+m)
            D[k]=2*g-D[i]-D[j]
            A,B,C=[.5*s*(D[l]-s*f[l]) for l in range(3)]
            return J*S*S*R/(64*z)*trace5(A,B,C,S,u,x,y)
        terms.append((real(1)+real(-1))/2)
    if details: return np.array([*terms,antenna(x,y)*V,V]).T
    return np.stack([rho*(sum(terms)-antenna(x,y)*V),1.5*V],axis=-1)

def adapted(v,u,z):
    # Balance two collinear maps with a common angular transform.
    sz=np.sqrt(z)
    a=np.arctan(1/sz)
    vv=v.copy()
    def shift(i):
        local=2*v[:,i]-1
        v1=sz*np.tan(a*local)
        vv[:,i]=(1+v1)/2
        return (sz**2+v1**2)*a/sz
    jac=shift(0)
    # cos angle and reflected counterpart allow [0,pi/2]
    vv[:,3]=np.arctan(np.tan(v[:,3]*np.pi/2)*sz)/(2*np.pi)
    jac*=sz/(np.cos(v[:,3]*np.pi/2)**2+z*np.sin(v[:,3]*np.pi/2)**2)
    # Half uniform and half with enhanced probability at small beta
    t=v[:,2]*2
    b=np.where(t<1,z*np.minimum(t,1)/(1-(1-z)*np.minimum(t,1)),t-1)
    jac*=2/(1+z/(z+(1-z)*b)**2)
    vv[:,2]=b
    return jac[:,None]*cyl(vv,u,z)
