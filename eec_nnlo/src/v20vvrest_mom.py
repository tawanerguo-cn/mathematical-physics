"""Open H4 moments. Algebraic Legendre nodes with logarithmic end corrections.

Every truncation is a finite linear combination of physical kernel values.
The three face projections are integrated in their dummy coordinates exactly.
"""
from functools import lru_cache
from math import factorial
import ctypes,os,shutil
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre,eval_legendre
from v20virt_grid import angular_data,root,work,idx

@lru_cache(None)
def axis(n,mode=0):
    if n<2:raise ValueError('need at least two nodes')
    u,w=roots_legendre(n)
    x,w=(1+u)/2,w/2
    if not mode:return x,w
    # Correct at most two Mellin derivatives. Protect positivity even on very
    # short grids. The limiting estimate uses only the uniform weight bound.
    cases={1:[(1,1)],2:[(1,1),(1,2)],3:[(2,1),(2,2)],4:[(0,1)],5:[(1,1),(1,2),(1,3)]}
    pairs=cases[mode]
    lo=min(n-len(pairs),n//2)
    if lo<1:return x,w
    V=np.asarray([np.sqrt(2*k+1)*eval_legendre(k,u)for k in range(lo,n)]).T
    A=np.asarray([x**i*np.log(x)**j for i,j in pairs])
    b=np.asarray([(-1)**j*factorial(j)/(i+1)**(j+1)for i,j in pairs])
    B=(A*w)@V
    dv=V@np.linalg.lstsq(B,b-A@w,rcond=None)[0]
    if np.max(abs(dv))<=.5:w=w*(1+dv)
    return x,w

def angle(z,part,m):
    if part in (2,3):
        # w=tan(phi/2) to the left of the bend, w=cot(phi/2) to the right.
        xi=.5*(1+(1+np.sqrt(1-z))/np.sqrt(z))
        d=(np.sqrt(1+xi*xi)+1)/xi
        x,w=axis(m)
        a=x*d;b=x/d
        return np.r_[2*np.arctan(a),np.pi-2*np.arctan(b)],2/np.pi*np.r_[w*d/(1+a*a),w/d/(1+b*b)]
    else:
        return np.pi*(np.arange(2*m)+.5)/(2*m),np.ones(2*m)/(2*m)

def nodes(z,part,n,m,modes=(2,1,2),expo=(1,1,2),active='xyr',cutoff_level=None):
    if isinstance(n,int):n=(n,)*3
    a=[]
    for name,k,j,p in zip('xyr',n,modes,expo,strict=True):
        if name in active:
            t,w=axis(k,j)
            if cutoff_level is not None:
                if cutoff_level<0:raise ValueError('nonnegative cutoff level')
                eps=2.**(-12-cutoff_level)
                ok=(t>=eps)&(t<=1-eps)
                t,w=t[ok],w[ok]
            a.append((t**p,w*p*t**(p-1)))
        else:a.append((np.ones(1),np.ones(1)))
    a.append(angle(z,part,m))
    v=np.meshgrid(*(x for x,w in a),indexing='ij')
    w=np.prod(np.meshgrid(*(w for x,w in a),indexing='ij'),axis=0)
    return v,w/v[0]/v[1]

def faces(z,part,pts,mode='bulk'):
    """Bulk subtraction coefficients, or the integrated X, Y, XY distributions."""
    x,y,r,az=pts
    L=np.log(x)[...,None];M=np.log(y)[...,None]
    px=part<5;py=part<2 or part>=4
    s=c=o=0
    def geom(kind):return angular_data(z,part,x,y,r,az,kind)
    if px and mode in ('bulk','X'):
        ell,f=geom('soft')
        t,p,d=f(0),f(1),f(-1)
        z1=(p-d)/2;z2=(p+d)/2-t
        if mode=='bulk':s=-(t+L*z1+L*L*z2)
        else:
            q=ell[...,None]/4
            s=q*(t-q*z1/2+q*q*z2/3)
    if py and mode in ('bulk','Y'):
        ell,f=geom('col')
        t,p=f(0),f(1)
        if mode=='bulk':c=-(t+M*(p-t))
        else:
            q=ell[...,None]/2
            c=q*(t-q*(p-t)/2)
    if px and py:
        ell,f=geom('corner')
        t,p,q,w=f(0,0),f(1,0),f(-1,0),f(0,1)
        a=(p-q)/2;b=w-t;d=(p+q)/2-t;e=f(1,1)-p-w+t
        l=ell[...,None]
        if mode=='bulk':
            o=t+a*L+b*M+d*L**2+e*L*M
        elif mode=='X':
            U=(l+2*M)/4
            o=-U*(t+M*b-U*(a+M*e)/2+U*U*d/3)
        elif mode=='Y':
            U=(l+4*L)/2
            o=-U*(t+L*a+L**2*d-U*(b+L*e)/2)
        elif mode=='XY':
            o=(l*l/8)*(t/2-l/6*(a/4+b/2)+l*l/24*(d+e)/8)
        else:raise ValueError(mode)
    return s+c+o

def face_integral(z,n,m,modes=(2,1,2),expo=(1,1,2),cutoff_level=None):
    result=np.zeros((6,6),dtype=float)
    for part in range(6):
        px=part<5;py=part<2 or part>=4
        for mode,active,ok in [('X','yr',px),('Y','xr',py),('XY','r',px and py)]:
            if ok:
                v,w=nodes(z,part,n,m,modes,expo,active,cutoff_level)
                term=faces(z,part,v,mode)
                result[part]+=(term*w[...,None]).sum(axis=(0,1,2,3))
    return result

@lru_cache(None)
def load_kernel(kind='full'):
    """Read only locally available binaries built by v20virt."""
    tag,name,size={'Fff':('fff','batch',1),'f':('af2ext','faf',6),'fquad':('af2quad','faf',6),
          'full':('full_extended','full',6),'quad':('full_quad','full',6)}[kind]
    path=work/(tag+'.dll')
    if not path.exists():raise FileNotFoundError('rebuild v20virt libraries before these checks: '+str(path))
    with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
        f=getattr(ctypes.CDLL(str(path)),name)
    f.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];f.restype=None
    def call(s):
        s=np.ascontiguousarray(s,dtype='d')
        out=np.zeros(s.shape[:-1]+(size,))
        f(s.size//6,s.ctypes.data,out.ctypes.data)
        return out
    return call

def fff_bulk(z,n,m,modes=(2,1,2),expo=(1,1,2)):
    """Specialised Fff check. Direct CDR four-quark trace, no H4 input."""
    kernel=load_kernel('Fff')
    ans=[]
    for part in range(6):
        (x,y,r,a),w=nodes(z,part,n,m,modes,expo)
        def geom(mode):return angular_data(z,part,x,y,r,a,mode)
        s,W=geom('hard')
        val=W*kernel(s)[...,0]
        if part not in (2,3):
            v,V=geom('colraw')
            i,j=(part,2)if part<2 else(2,3)
            k,l=[t for t in range(4)if t not in (i,j)]
            P,Q=v[...,idx(i,k)],v[...,idx(j,k)]
            A=P+Q;B=v[...,idx(i,l)]+v[...,idx(j,l)]
            T=A/B+B/A+2*v[...,idx(k,l)]/(A*B)
            den=v[...,idx(i,j)]
            val-=V/den*T*(1-2*P*Q/A**2)*(4*np.log(den)/3-20/9+8*np.log(y)/3)
        ans.append(np.sum(val*w))
    return np.array(ans)
