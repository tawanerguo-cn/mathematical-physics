"""All nondegenerate Dalitz shapes. Laurent poles in u=-eps of an interior T strip."""
from v13wall_kernel import kernel,cols,root,np
from v12ang import weight,geometry,gauss
from itertools import permutations
import json
R=np.longdouble
def shape(w):
    w=np.array(w,dtype=R)
    assert np.min(w)>0 and np.max(w)<1 and abs(sum(w)-2)<1e-14
    return w*2/sum(w)
def angles(w):
    return {(k,l):(1-w[m])/(w[k]*w[l]) for k,l,m in permutations(range(3))}
def faces(z,v,t,w,cut=None,na=72):
    w=shape(w);D=angles(w)
    t=np.asarray(t,dtype=R);v=np.asarray(v,dtype=R)
    A,B,C,S,*_=geometry(z,v,t)
    W=weight(z,v,t)
    out=0
    for a,b in ((A,B),(B,A)):
        for k,l,m in [(0,1,2),(1,2,0),(2,0,1)]:
            H=C+b*w[k]*t;X=C*b*w[k]*t/H**2
            U=(a/w[k]+S)*(1-w[m]);V=(a/w[k]+S)*(1-w[l])
            c=S*(1-w[k])
            def vals(i):
                d=D[k,i]
                return b*w[i]*(t+d-2*t*d),b*w[i]*abs(t-d)
            y,p=vals(l);r,q=vals(m)
            s2=(y-p)*(y+p)
            args=(X,H,U,V,c)
            if cut is None:
                val=kernel(*args,y,r,s2,p,q)
            else:
                # Direct quadrature on a phi interval with both forbidden caps excised.
                s=np.sqrt(s2)
                L=np.arccos(np.clip((y-b*w[l]*cut)/s,-1,1))
                J=np.arccos(np.clip((r-b*w[m]*cut)/s,-1,1))
                x,g=gauss(na,0,1)
                val=0
                for first in [True,False]:
                    h=(np.pi-L-J)[...,None]/2
                    phi=(L if first else J)[...,None]+h*x*x
                    u=2*s[...,None]*np.sin(phi/2)**2
                    if first:
                        Y=(p*p/(y+s))[...,None]+u;Z=(r+s)[...,None]-u
                    else:
                        Y=(y+s)[...,None]-u;Z=(q*q/(r+s))[...,None]+u
                    raw=kernel(*(p0[...,None] for p0 in args),Y,Z,0,Y,Z)
                    val=val+np.sum(raw*(2*h*x*g/np.pi)[...,None],axis=-2)
            out=out+val*(W/(X*a*w[k]))[...,None]
    return out
def walls(z,v,w,lo,hi,caps=False):
    w=shape(w);D=angles(w);v=np.asarray(v,dtype=R)
    assert 0<lo<hi<=z<1 and np.all((0<v)&(v<1))
    out={}
    for (k,l),t in D.items():
        assert t not in (lo,hi)
        if not lo<t<hi:continue
        m=3-k-l
        a,b,c,S,L,g=geometry(z,v,t)
        X=a*S*w[k]/(a+S*w[k])**2;Y=b*S*w[l]/(b+S*w[l])**2
        H=c*(a+S*w[k])*(b+S*w[l])/(a*b)
        J=(a/w[k]+S)*(1-w[l]);K=(b/w[l]+S)*(1-w[k])
        assert np.max(abs(H+J+K-1))<1e-12
        e=-1j*R('1e-18')
        N=lambda a,b,c:(1-e)*(2*a+(1-e)*(b*b+c*c)-2*e*b*c)
        q=lambda x:2/x-3-e
        gg=lambda x:2*(1-x)**2/x
        ff=lambda x:2-4*x/(1-e)
        f=N(H,J,K)*q(X)*q(Y)/(6*J*K)
        def mixed(fun):return (K*N(K,H,J)*fun(X)*q(Y)+J*N(J,H,K)*fun(Y)*q(X))/(6*H*J*K)
        r=0 if caps else (J**2*Y*q(X)+K**2*X*q(Y))/(3*J*K*H)
        scale=weight(z,v,t)/(a*b*w[k]*w[l])
        val=scale[...,None]*np.stack([f,mixed(gg)+2*e*(e-1)*(2*e-1)*r,0*f,mixed(ff)+4*e*(2*e-1)*r,0*f,0*f],axis=-1)
        # d log N5=-7, d log B^-2=4
        df=-3+np.log(z*(1-z)*L**4*S**2*(v*(1-v)/g)**2*np.prod(1-w))
        df+=2-np.log(t*(1-t)) if caps else 2-3*np.log(t*(1-t))+2*np.log((t-lo)*(hi-t))
        out[t]=out.get(t,0)+np.stack([val.real,val.imag/R('1e-18')+val.real*df[...,None]])
    return out
def bywall(z,v,w,lo,hi,n=24):
    z=R(z);v=np.asarray(v,dtype=R)
    data=walls(z,v,w,lo,hi)
    res=sum(data.values(),np.zeros((2,*v.shape,6),dtype=R))
    bounds=[lo,*sorted(data),hi]
    for a,b in zip(bounds,bounds[1:]):
        t,g=gauss(n,a,b)
        y=faces(z,v[...,None],t,w)
        for d,q in data.items():
            y-=2*q[0][...,None,:]/abs(t-d)[:,None]
        res[1]+=np.einsum('i,...ij->...j',g,y)
    return res
def integrate(z,w,lo,hi,n,m):
    x,g=gauss(n,0,1)
    # polynomial interpolation weights for 2 log v(1-v)
    moments=np.array([-4]+[-2*(1+(-1)**k)/(k*(k+1)) for k in range(1,n)])
    gl=g*(np.polynomial.legendre.legvander(2*x-1,n-1)@(moments*np.arange(1,2*n,2)))
    y=bywall(z,x,w,lo,hi,m)
    p=np.einsum('i,kij->kj',g,y)
    p[1]+=(gl-2*g*np.log(x*(1-x)))@y[0]
    return p
def caps(z,v,w,lo,hi,radius,n=28,na=52):
    """Small disjoint cap projections strictly within T strip."""
    tau=R(radius)**2;w=shape(w);z=R(z);v=R(v)
    data=walls(z,v,w,lo,hi,True)
    total=sum(data.values(),np.zeros((2,6),dtype=R))
    res=total[1]+2*np.log(tau)*total[0]
    left=lo
    for d in sorted(set(angles(w).values())):
        a,b=[d+(1-2*d)*tau+i*2*np.sqrt(tau*(1-tau)*d*(1-d)) for i in [-1,1]]
        if b<lo or a>hi:continue
        assert left<a<b<hi
        x,g=gauss(n,-np.pi/2,np.pi/2)
        t=(a+b)/2+(b-a)/2*np.sin(x)
        res+=(g*np.cos(x)*(b-a)/2)@faces(z,v,t,w,tau,na)
        left=b
    bounds=[lo,*sorted(data),hi]
    for l,r in zip(bounds,bounds[1:]):
        for d,s,b in ((l,1,r if r==hi else (l+r)/2),(r,-1,l if l==lo else (l+r)/2)):
            if d not in data:continue
            a=s*(1-2*d)*tau+2*np.sqrt(tau*(1-tau)*d*(1-d))
            x,g=gauss(n,np.log(a),np.log(abs(b-d)))
            res+=(g*np.exp(x))@faces(z,v,d+s*np.exp(x),w)
    if not data:
        t,g=gauss(n,lo,hi)
        res+=g@faces(z,v,t,w)
    return res
def energy(z,w,lo,hi,n,m):
    x,g=gauss(n,0,1)
    moments=np.array([-1]+[(-1)**(k+1)/(k*(k+1)) for k in range(1,n)])
    gl=g*(np.polynomial.legendre.legvander(2*x-1,n-1)@(moments*np.arange(1,2*n,2)))
    out=0
    for v in [x**3/2,1-x**3/2]:
        a,b=bywall(z,v,w,lo,hi,m)
        h=1.5*x*x
        out=out+np.stack([(g*h)@a,(g*h)@b+6*((gl-g*np.log(x))*h)@a])
    return out
