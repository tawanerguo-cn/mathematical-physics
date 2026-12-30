"""Local primary real remainder at fixed light-cone (e,q). Smooth angular tests only.
q=u/e**2, e=K0+|K|. No virtual terms or delta contacts.
"""
import json
import numpy as np
from primary_fixed import ROOT,five,antenna,born,dot,trace5,_coeff
from primary_sub import p2,born_coefficients
from primary_fixed_mc import stats,net
from primary_boundary import obs,sub
from multiprocessing import Pool

def real_F(A,B,S,u):
    return (A*B-u)*(A**-2+B**-2)+2*(1+u)*S/(A*B)

def kin(v,q):
    e,t,rho,b,h,m,phi=v.T[:7]
    S=(1-e)*(1-e*q)
    k=e*(1-q)/2
    E=e*(1+q)/2
    ct=2*t-1
    st=2*np.sqrt(t*(1-t))
    u=e*e*q
    Z=np.zeros_like(t)
    p=np.stack([1-E-k*ct,np.sqrt(S)*st,Z,(1-E)*ct-k],axis=1)/2
    a=np.stack([1-E+k*ct,-np.sqrt(S)*st,Z,-(1-E)*ct-k],axis=1)/2
    K=np.stack([E,Z,Z,k],axis=1)
    m=2*m-1;phi=2*np.pi*phi
    D=np.sqrt(u*(1-m*m))
    d=np.stack([E+k*m,D*np.cos(phi),D*np.sin(phi),k+E*m],axis=1)/2
    x=rho*b/2;y=rho-x
    p4=np.stack([p,a,d,K-d],axis=1)
    p5=five(p4,(S,k,E,ct,st,u),x,y,h)
    return p4,p5,K,S,u,x,y

def correlated(p,K,a):
    # EEC moments for cross-pairs. Exact second-order residual in the daughter angles.
    # W=6z(1-z) z^j, j=0,1,2. Weighted daughter mean of z is the massive value.
    W=obs(p)
    R=np.zeros_like(W)
    E=K[:,0]
    t=a[:,0]/E
    for i in range(p.shape[1]):
        f=p[:,i]
        x=f[:,0]
        z=dot(f,K)/(2*x*E)
        w=6*dot(f,K)*(1-z)
        W+=np.stack([w,w*z,w*z*z],axis=1)
        C=K-a
        dz=dot(f,a)/(2*x*a[:,0])-dot(f,C)/(2*x*C[:,0])
        h1=(1-2*t)*dz
        h2=(1-3*t*(1-t))*dz*dz
        r=-12*x*E*t*(1-t)*dz*dz
        R+=np.stack([r,r*(3*z-1+h1),r*(6*z*z-3*z+(4*z-1)*h1+h2)],axis=1)
    return W,R

def subtract_mass(a,b,g,K,u,measure=obs):
    P=a+b+K
    R=1-2*g[:,0]
    A=(2*dot(a,K)+u)/R;B=(2*dot(b,K)+u)/R
    # CS map fixing the direction of b
    h=b*(R/(2*dot(P,b)))[:,None]
    p=P-h
    X=2*dot(p,g);Y=2*dot(h,g)
    F=real_F(A,B,2*dot(a,b)/R,u/R)
    return (F/R*antenna(X,Y))[:,None]*measure(np.stack([p,h,g],axis=1))

def local(v,q,cross=correlated,measure=obs):
    p4,p5,K,S,u,x,y=kin(v,q)
    a,b,d,l,g=p5.transpose(1,0,2)
    p,r=p4[:,:2].transpose(1,0,2)
    A,B,C=dot(a,K),dot(b,K),dot(g,K)
    X,Y=S*x,S*y
    den,mon,M=_coeff(4)
    prop=np.array([S,S,X,2*A+u,X+2*(A+C)+u,Y,2*B+u,Y+2*(B+C)+u])
    raw=np.array([S*(1-x-y)/2,X/2,Y/2,A,B,C,u,np.ones_like(S)])
    pro=1/(prop[den[:,0]]*prop[den[:,1]]*prop[den[:,2]]*prop[den[:,3]])
    num=raw[mon[:,0]]*raw[mon[:,1]]*raw[mon[:,2]]
    R=np.sum(pro*(M[::8]@num),axis=0)/16
    F=real_F(2*dot(p,K)+u,2*dot(r,K)+u,S,u)
    W5,D5=cross(p5[:,[0,1,4]],K,d)
    W4,D4=cross(p4[:,:2],K,d)
    body=R[:,None]*W5-(antenna(x,y)/S*F)[:,None]*W4
    if np.all(u>0):
        n=(d-l)/np.sqrt(u)[:,None]
        hh,t,rr,ss,vv=born_coefficients(2*dot(p,K)+u,2*dot(r,K)+u,u,S)
        j1=dot(n,p);j2=dot(n,r)
        uB=2*(hh-t-rr*j1*j1-ss*j1*j2-vv*j2*j2)
        body+=(3*u/64*p2(p5,S,x,y,u))[:,None]*D5-(3/32*antenna(x,y)/S*uB)[:,None]*D4
    body-=.5*(subtract_mass(a,b,g,K,u,measure)+subtract_mass(b,a,g,K,u,measure))
    return (v[:,0]*(1-q)**2*S*v[:,2])[:,None]*body

def integrand(v):
    q=v[:,7]**2
    zero=local(v,0.)
    finite=local(v,q)
    return np.column_stack([zero,(2/3)*((finite-zero)*(2/v[:,7,None])+2*np.log(v[:,0,None])*zero)])

def work(i):
    def fn(v):
        if i<12:return integrand(v)
        q=v[:,7]**3
        zero=local(v,0.)
        finite=local(v,q)
        return np.column_stack([zero,(2/3)*((finite-zero)*(3/v[:,7,None])+2*np.log(v[:,0,None])*zero)])
    return net(fn,8,17,302211+i)
def run():
    with Pool(6) as pool:r=pool.map(work,range(24))
    out=dict(columns=['F0_C','F0_zC','F0_z2C','res_C','res_zC','res_z2C'],where='res means integrated b(F-F0)/u, excludes H and 3B/2 and primary SS',
             seed=302211,power=17,quadratic=stats(r[:12]),cubic=stats(r[12:]),all=stats(r))
    for key in ('quadratic','cubic','all'):print(key,out[key]['mean'],out[key]['se'],flush=True)
    (ROOT/'results/primary_local.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
