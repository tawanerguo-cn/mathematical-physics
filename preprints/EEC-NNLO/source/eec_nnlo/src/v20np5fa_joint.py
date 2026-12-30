"""Closed soft-soft angular projections in the flat-energy coordinates."""
import numpy as np
from functools import lru_cache
from mpmath import mp
from v20np5fa_real import cells
from v20np5fa_counter import tree
from v20np5fa_kernels import save
@lru_cache(None)
def constants():
    z2,z3,z4=map(mp.zeta,[2,3,4])
    f=lambda y:mp.log1p(y)-z2*y/(1+y)**2
    I=lambda f:mp.quad(lambda t:f(t)/t,[0,1])
    a=-3*z3/4+z2*mp.log(2);b=7*z4/4-z2*z2
    c=z3/4-z2*(1-mp.log(2))+z2**2/12
    assert abs(I(lambda t:f(t)**2)-c)<mp.mpf('1e-20')
    d=I(lambda t:mp.log(t)*f(t)**2)
    e=I(lambda t:f(t)**3)
    h=I(lambda t:6*f(t)*mp.polylog(2,t))+3*z4
    return a,b,c,d,e,h
@lru_cache(None)
def cap(g,w,right):
    a,b,c,d,e,h=constants()
    z3,z4=mp.zeta(3),mp.zeta(4)
    return (w*a-g*(c+2*right*z3)/2,
            w*w*b/2-w*g*(d-2*right*z4)/2+g*g*(e+right*h)/6)
def axes(c):
    m,n,k,i,j,t,h,en,s,ref,f,r,u,v,w=map(int,c)
    l=(i+(1 if h&1 else -1))%5;rr=(j+(1 if h&2 else -1))%5
    if t>0:
        if t<4:yield v,w,False
        yield w,v,t in (3,5)
    else:
        if l in ((j+1)%5,(j+4)%5):yield v,w,False
        if rr in ((i+1)%5,(i+4)%5):yield w,v,False


def K12(z,change=None):
    with mp.workdps(38):
        z=mp.mpf(str(z));L=-mp.log1p(-z);H=z/(1-z)
        @lru_cache(None)
        def hard(q):
            def f(t,k):
                E=(mp.expm1(t*L),mp.expm1((1-t)*L),mp.one)
                T=E[q];a,b=[E[l]for l in range(3)if l!=q]
                h=a*b;A=a*T;B=b*T
                F=L*h*(2*h*H+A*A+B*B)/(2*z*z*(1-z)*H**3)
                return F if k<0 else F*mp.log(E[k])
            return tuple(mp.quad(lambda t:f(t,k),[0,1])for k in (-1,0,1))
        W=mp.zero;U=mp.zero
        for c in cells(True,False):
            m,n,k,i,j,t,h,en,s,ref,act,r,u,v,w=map(int,c)
            if (t and h) or act&3!=3:continue
            g=next(l for l,p in enumerate((m,n,k))if p not in (0,4))
            co=mp.mpf(4*ref)/(r*u)
            a,b,d=hard(g)
            Li=2*(b,d,0)[g]-3*a*mp.log(H)
            if not (m==0 and n==4):
                if t:
                    left=(i+4)%5;right=(j+1)%5
                    p=left if t in (1,2,4)else right
                    q=left if t in (1,4)else right
                else:
                    p=(i+(1 if h&1 else -1))%5
                    q=(j+(1 if h&2 else -1))%5
                Li+=2*sum((b if l==m else d if l==n else 0)for l in [p,q])
            for ax in axes(c):
                x,y=cap(*ax)
                W+=co*a*x
                U+=co*(a*y+x*Li)
            if change is not None:
                x,y=change(c)
                W+=co*a*x
                U+=co*(a*y+x*Li)
        return np.array([0.,0.,0.,float(W),float(U)])



def energy(p,q,delta):
    D=p+q;u=delta/D
    f=np.empty_like(u)
    ok=abs(u)>.001
    f[ok]=(np.log(p)-np.log(q))[ok]/(2*u[ok])-1
    r=u[~ok]**2
    f[~ok]=r*(1/3+r*(1/5+r/7))
    return 4*((1-3*p-q)*(1+f)/D+p*f)
def J14(n):
    t,w=np.polynomial.legendre.leggauss(n)
    t=(1+t)/2;w=w/2
    y=1-t;a=t**4;b=y**3
    x=(a/(a+b))[:,None];m=y[:,None]**3/(a+b)[:,None]
    wx=(w*(4/t+3/y)*b/(a+b))[:,None]
    ang=np.pi*y**3
    c=-np.cos(ang)
    wp=w*3*y**2
    R=np.sqrt(x);L=(m/(1+R))**2+4*R*np.sin(ang/2)**2
    A=energy(x,L,-1-2*R*c)
    B=energy(1/x,L/x,-1-2*c/R)
    ell=np.log1p(x)-np.pi**2/6*x/(1+x)**2
    v=(2*ell-np.log(L))*(A+B)-np.log(x)*A
    return float(np.sum(wx*wp*v))
def prediction(z,n=128):
    with mp.workdps(35):
        L=float(tree(mp.mpf(str(z)),mp.zero))
    a=K12(z);j=J14(n)
    return dict(z=z,n=n,soft12=a.tolist(),joint14_leading=j*L/2,J14=j,J14_low=J14(n//2))
if __name__=='__main__':
    for z in [.25,.5,.75]:
        v=prediction(z)
        print(v,flush=True)
        save('joint_'+str(z),v)



def tail_integral(p,q,delta,b):
    """Integral of |log(t/c)| times the subtracted soft kernel.
    b=log(c)+.5 log(PR/(QS)). All arguments broadcast.
    """
    from scipy.special import spence
    p,q,d,B=np.broadcast_arrays(p,q,delta,np.abs(b))
    u=d/(p+q);small=abs(u)<.01
    s=np.where(small,1,d)
    a=(np.log(p)-np.log(q))/2
    X=np.exp(a-B);Y=np.exp(-a-B)
    li=spence(1+Y)-spence(1+X)
    C=1-3*p-q
    H=(C+p*(p+q))*li/s-p*(np.log1p(X)+np.log1p(Y))
    if np.any(small):
        y=u[small]
        t=np.arctanh(y)**2
        r=1/(1+np.exp(B[small]))
        g=-np.log1p(-r);g2=r*(1-r)
        g4=g2*(1-6*r+6*r*r)
        g6=g2*(1-r*(30-r*(150-r*(240-120*r))))
        f=t*(1/3+t*(-1/45+t*(2/945-t/4725)))
        c=1+f
        D=g+t*(g2/6+t*(g4/120+t*g6/5040))
        Q=2*f*g+t*((c/3-1)*g2+t*((c/60-1/12)*g4+t*(c/2520-1/360)*g6))
        H[small]=2*C[small]*c/(p[small]+q[small])*D+p[small]*Q
    return B*energy(p,q,d)+4*H
def nodes(n):
    t,w=np.polynomial.legendre.leggauss(n)
    return (1+t)/2,w/2
def angular(n):
    t,w=nodes(n)
    y=1-t;a=t**4;b=y**3
    x=(a/(a+b))[:,None];m=y[:,None]**3/(a+b)[:,None]
    wx=(w*(4/t+3/y)*b/(a+b))[:,None]
    ang=np.pi*y**3
    c=-np.cos(ang)
    wp=w*3*y**2
    R=np.sqrt(x);L=(m/(1+R))**2+4*R*np.sin(ang/2)**2
    A=(x,L,-1-2*R*c)
    B=(1/x,L/x,-1-2*c/R)
    ell=np.log1p(x)-np.pi**2/6*x/(1+x)**2
    return A,B,ell,wx*wp
def endcap(n):
    # Both energy orders, covered by a single integral on the whole positive axis.
    A,B,e,w=angular(n)
    x,l,_=A
    r=np.log(x);s=np.log(l)
    out=np.zeros((6,2))
    for k,Y,arg in [(1,A,(r-s)/2),(3,A,-(r+s)/2),(4,B,-s/2),(5,B,-s/2)]:
        D=e if k in (1,4)else e-s
        j=tail_integral(*Y,arg);i=energy(*Y)
        out[k]=np.sum(w*D*i),np.sum(w*D*((r-D)*i-2*j))
    I=energy(*A)
    out[2]=np.sum(-w*r*I),np.sum(-w*r*r*I)
    return out
def both_hard(z,c,n):
    t,w=nodes(n)
    # Cluster both logarithmic detector endpoints.
    a=t**4;b=(1-t)**4
    u=a/(a+b);v=b/(a+b)
    w=w*4*t**3*(1-t)**3/(a+b)**2
    ell=-np.log1p(-z);M=z/(1-z)
    m,h,k,i,j,t0,side,en,sh,ref=map(int,c[:10])
    E={m:np.expm1(u*ell),h:np.expm1(v*ell),k:np.ones(n)}
    g=6-i-j
    H=E[0]*E[4];A=E[0]*E[g];B=E[4]*E[g]
    den=w*ell*H*ref*(2*H*M+A*A+B*B)/(2*z*z*(1-z)*M**3)
    left=i-1;right=j+1
    a=E[left];b=E[right]
    if m==0 and h==4:a=b=np.ones(n)
    L0=2*np.log(E[g])-3*np.log(M)
    return den,L0,np.log(a),np.log(b)



def leading_cells():
    for c in cells(True,False):
        if c[5]==2 and not c[6] and not c[7] and (c[10]&3)==3:yield c
def K14(z,n=30,m=20):
    end=endcap(n)
    A,B,ell,W=angular(n);p,q,d=A
    x,w=nodes(m)
    xi=np.log(p)[:,:,None]*(x-.5)-.5*np.log(q)[:,:,None]
    coeff=W*np.log(p)
    tree=0.;out=np.zeros((6,2))
    # For type 2 the ratio integral also depends on the detector variable.
    @lru_cache(None)
    def mixed(offset):
        j=tail_integral(p[:,:,None],q[:,:,None],d[:,:,None],xi+offset)
        return np.sum(coeff*np.sum(j*w,axis=-1))
    for c in leading_cells():
        g,L0,a,b=both_hard(z,c,m)
        v=g.sum()/4
        tree+=v
        for k in range(1,6):
            L=L0+2*((a if k in (1,2,4)else b)+(a if k in (1,4)else b))
            out[k]+=v*end[k]
            out[k,1]+=(g@L)*end[k,0]/4
        out[2,1]+=sum(g0*mixed(h)for g0,h in zip(g,a-b))/2
    return out,tree
def run(z,n,m):
    t0=__import__('time').monotonic()
    out,L=K14(z,n,m)
    print(z,n,m,'factor',L,'J',out.sum(0)/L,'val',out.sum(0),'elapsed',__import__('time').monotonic()-t0,flush=True)
    save('joint14_%s_%s_%s'%(z,n,m),dict(z=z,n=n,m=m,series=out.sum(0).tolist(),parts=out.tolist(),factor=L))



def mc(z,n,seed,reps):
    from scipy.stats import qmc
    from v20np5fa_flat import evaluate,groups
    from v20np5fa_bulk import modes
    obs=[]
    for j in range(reps):
        X=qmc.Sobol(7,scramble=True,seed=seed+j).random_base2(n)
        y=np.zeros((len(X),2,5))
        for h,(d,mode,b) in enumerate(zip(groups(cells(True,False)),modes(),[1,3,3])):
            c=d[((d[:,5]==0)|(d[:,6]==0))&((d[:,10]&3)==3)]
            if not len(c):continue
            x=X.copy()
            x[:,4]=1-X[:,4]**b
            jac=b*X[:,4]**(b-1)
            for adj in (False,True):
                tab=c[(c[:,5]>0)==adj]
                if not len(tab):continue
                v=evaluate(z,tab,x,2.5,mode+8192+131072+262144)*jac[:,None,None]
                y[:,0]+=v[:,[4,8,12]].sum(1)
                if adj:y[:,1]+=v[:,[6,10,14]].sum(1)
        obs.append(y.mean(0))
    val=np.array(obs)
    U=val.mean(0);V=val.std(0)/np.sqrt(reps-1)
    print('joint_mc',z,n,reps,U,'sem',V,flush=True)
    save('joint_mc_%s_%d_%d'%(z,n,seed),dict(z=z,n=n,seed=seed,reps=reps,rows=val.tolist(),mean=U.tolist(),sem=V.tolist()))



def one_dimensional(dps=90):
    # Independent one-dimensional reduction. The -2 is the exact effect of
    # subtracting 1/t - 2u/t^2 before interchanging 0<u<t<1.
    with mp.workdps(dps):
        log=mp.log
        def A(t):
            a=mp.sqrt(abs(1-4*t))
            f=(2 if t==mp.mpf('.25') else ((2*log((1+a)/2)-log(t))/a if t<mp.mpf('.25')
                                                   else 2*mp.atan(a)/a))
            return (1-4*t+2*t*t)*f+(1-t)*log(t)-2*t
        def B(t):
            f=4*mp.atan(mp.sqrt(t/(4-t)))/mp.sqrt(t*(4-t))
            return (t-4+2/t)*f-2/t
        z=mp.zeta(2)
        def R(t):
            q=mp.log1p(t)-z*t/(1+t)**2
            a=A(t)
            return 2*(2*q*(a+B(t))-log(t)*a)/t
        def S(t):
            c=t*(1-t)
            v=(1-t)*(2-1/t-1/t**2+2/t**3)
            v+=(8-4*c-3/t-2/(1-t))*log(t)
            v+=(1/t+2/(1-t)+4/t**2+2*(1-t)/t**4-4+2*c)*mp.log1p(-c)
            return -4*mp.log1p(-t)*v
        eps=mp.mpf(10)**(-dps//4)
        a=mp.quad(R,[eps,mp.mpf('.25'),1])
        b=mp.quad(S,[eps,mp.mpf('.5'),1-eps])
        return [mp.nstr(y,dps//4)for y in (a,b,a+b-2)]

