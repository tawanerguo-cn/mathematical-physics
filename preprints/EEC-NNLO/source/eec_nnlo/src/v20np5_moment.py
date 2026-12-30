"""Daughter integral for the complete non-flavour pair face.
Coordinate x is the smaller daughter fraction; every finite part uses the
same x cutoff. Endpoint residues must cancel in each of the five kernels."""
from functools import lru_cache
import math
import numpy as np
import mpmath as mp
from scipy.special import expn
from v20napair_moment import breaks,_arcs
CUT=math.exp(-np.euler_gamma)

@lru_cache(512)
def arcs(tri,p,label):
    # label=0 (merged), 1 (x kept), 2 (y kept). The omitted-parent
    # triangle is the only one whose scaling differs across these three.
    forms=[]
    for i,w in enumerate(tri):
        if w<=0:continue
        a=math.sqrt(w/max(tri))
        if i==p:
            forms.append([(a,0.,float(i==3)),(0.,a,float(i==3)),(a,-a,float(i==3))][label])
        else:
            forms.extend([(0.,a,.5*float(i==3)),(a,-a,.5*float(i==3))])
    b=breaks(forms)
    return [z for l,r in zip(b,b[1:])for z in _arcs(forms,l,r)]

@lru_cache(512)
def endpoint(n,A,d):
    # (dx/x, log(x) dx/x) on (0,d). The A=0, j=0 row is finite-part
    # with an absolute cutoff on x, not on the local coordinate w=x/d.
    k=np.arange(n)
    if A==0:
        J=1./np.maximum(1,k);K=-J*J+math.log(d)*J
        J[0]=math.log(d);K[0]=.5*math.log(d)**2
        return J,K
    a=A/d
    if a>730 or a-A>700:return np.zeros(n),np.zeros(n)
    J=expn(k+1,a)
    j=min(n-1,int(a))
    K=np.empty(n)
    with mp.workdps(25):
        K[j]=float(mp.diff(lambda v:mp.expint(v,a),j+1))
    for i in range(j+1,n):K[i]=(-J[i]-a*K[i-1])/i
    for i in range(j,0,-1):K[i-1]=(-J[i]-i*K[i])/a
    return J*math.exp(A),(K+math.log(d)*J)*math.exp(A)

def parts(c,d,P,Q,B):
    # On the first arc retain the singular exp(-A/x) in the moment.
    # Subdivide geometrically before evaluating exp(-B x/y) on its circle.
    if not c and B*d>1.:
        # When the parent arc is x=d*w, replace w by w/2 in the left child.
        # The right child uses x=3d/4+d*w/4.
        from numpy.polynomial import Polynomial as Poly
        left,right=Poly([0,.5]),Poly([.75,.25])
        yield from parts(0,d/2,P(left),Q(left),B)
        yield .75*d,.25*d,P(right),Q(right)
    else:
        yield c,d,P,Q

def polynomial(x,shape):
    y=1-x;X=x*y
    if shape=='u':return 1.,0.
    if shape=='q':return 1-1.5*X,.5*X
    if shape=='g':return 1-2*X+X*X,0.
    if shape=='x':return 2*x-2*X+y*X,y*X
    if shape=='y':return 2*y-2*X+x*X,x*X
    raise ValueError(shape)

@lru_cache(2048)
def piece(tri,p,label,A,B,shape,n):
    # Returns two finite coefficients and the two endpoint log coefficients.
    # A and B are the full exponents multiplying y/x and x/y, respectively.
    circle=np.exp(2j*np.pi*np.arange(n)/n)
    even=(1+(-1.)**np.arange(n))/(np.arange(n)+1)
    sx,sy=[(1,1),(-1,1),(1,-1)][label]
    v=np.zeros(4)
    for c0,d0,P0,Q0,_ in arcs(tri,p,label):
        for c,d,P,Q in parts(c0,d0,P0,Q0,B):
            x=c+d*circle;y=1-x
            t,u=polynomial(x,shape)
            w=2*P(circle)/Q(circle)/y
            if c:
                w*=d*np.exp(-A*y/x-B*x/y)/x
                f=w*t;g=w*(u+2*t*(sx*np.log(x)+sy*np.log(y)))
                a,b=(np.fft.fft([f,g],axis=1)/n).real
                v[:2]+=[a@even,b@even]
            else:
                w*=np.exp(-B*x/y)
                a,b=(np.fft.fft([w*t,w*(u+2*t*sy*np.log(y))],axis=1)/n).real
                J,K=endpoint(n,A,d)
                if not A:
                    # Supply the exact zeroth Taylor coefficient, preventing
                    # contamination of the cutoff cancellation by aliasing.
                    a[0],b[0]=np.asarray(polynomial(0.,shape))*2*P(0.)/Q(0.)
                    assert not b[0]
                    v[2:]+=[a[0],sx*a[0]]
                v[:2]+=[a@J,b@J+2*sx*(a@K)]
    return v

def kernels(tri,p,beta=0.,n=72):
    """Returns h_q, h_g, soft-q, soft-g, soft-Delta integrated in 2dx.
    The 3 soft kernels have their common rational factor times exp(-alpha)
    removed. beta is the other eikonal exponent."""
    if p not in (0,1,3) or beta<0 or n<4:raise ValueError((p,beta,n))
    tri=tuple(map(float,tri))
    def row(label,A=0.,B=0.,shape='u'):
        return piece(tri,p,label,A+(CUT if label==1 else 0),B+(CUT if label==2 else 0),shape,n)
    w=math.exp(-beta)
    def shifted(c):
        return w*row(0,beta,0,c),w*row(0,0,beta,c)
    gg,gh=shifted('g');xx,xy=shifted('x');yx,yy=shifted('y')
    b=row(1)+row(2)
    hq=row(0,shape='q')-b
    hg=row(0,shape='g')-b
    sq=w*b-(xx+yy)/2
    u=row(1,0,beta)+row(2,beta,0)
    sg=(w*b+u-gg-gh)/2
    sd=(u-w*b)/2-(xy-xx-yy+yx)/4
    out=np.array([hq,hg,sq,sg,sd])
    if not np.max(abs(out[:,2:]))<2.e-10:raise ArithmeticError(('uncancelled endpoint',out))
    return out[:,:2]
