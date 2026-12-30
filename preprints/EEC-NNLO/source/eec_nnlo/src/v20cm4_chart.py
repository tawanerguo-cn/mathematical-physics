"""Ordered four-parton invariants. The only log faces after the C
measurement are soft leg 3 and collinear pair 23. Zero-based labelling.
The common six-colour kernel already sums the six choices of detector pair.
"""
from itertools import combinations
from functools import lru_cache
import numpy as np
from v20virt_grid import hard, soft, col, colors, idx, Z, qv, gv, pv, quadrature

E = tuple(combinations(range(4),2))
B = np.array([0,1,2,2,1,0])
CHARTS = tuple((s,j,f) for s in range(3) for j in range(-int(s==0),5) for f in range(2))
def chart(key):
    s,j,f = key
    # q is the shortest side of the triangle of products of opposite edges.
    # For 01|23 smallest, first split q against the middle scale ratio b.
    m = np.eye(4,dtype=int)
    if j == -1: m[1] += m[3]
    elif j == 0:
        m[0] += m[3]
        m[2] += m[3]
    elif j == 1:
        m[3] += m[2]
        m[0] += m[3]
    elif j == 2:
        m[3] += m[0]
        m[2] += m[3]
    elif j == 3:
        m[0] += m[2]
        m[3] += m[0]
    elif j == 4:
        m[2] += m[0]
        m[3] += m[2]
    elif j != 5: raise ValueError(key)
    # 5 denotes an unsplit a,c chart for checks.
    if s==0 and j!=-1: m[3] += m[1]
    assert round(abs(np.linalg.det(m))) == 1
    r = np.vstack((m[:1]*0,np.cumsum(m[:3],axis=0)))
    e = np.array([r[a]+r[b]+(k==s)*m[3] for (a,b),k in zip(E,B)])
    h = np.min(e,axis=0)
    e -= h
    assert np.any(np.max(e,axis=1)==0)
    jac = 2*(np.sum(r,axis=0)+m[3])-4*h
    x = y = None
    for i,g in enumerate(e.T):
        if list(g)==[0,0,1,0,1,1]:x=i
        elif list(g)==[0,0,0,0,0,2]:y=i
        elif sum(g==0)>=3:
            legs=set(t for p,l in zip(E,g) if l==0 for t in p)
            assert len(legs)==4 and sum(g==0)<5
    assert x in (None,2) and y in (None,1,3)
    assert all(jac[i]==2 for i in (x,y) if i is not None)
    return m[3],e,jac,x,y,(s+1+f)%3
chart=lru_cache(None)(chart)

def powers(t,exp):
    out=1.
    for g,n in zip(t,exp):
        if n:out=out*(g if n==1 else g**n)
    return out

def geom(key,U,s=False,c=False):
    """On faces strip x from soft-3 edges, y^2 from s23, both from J."""
    qm,e,k,x,y,large=chart(key)
    t=list(U[:4])
    if s:t[x]=1.
    if c:t[y]=1.
    q=0. if c else powers(t,qm)
    l=np.arccos(-q/2)
    phi=U[4]*l
    rho=np.sqrt(1+q*(q+2*np.cos(phi)))
    edges=[powers(t,h)*(rho if v==large else 1.) for h,v in zip(e,B)]
    M=sum(u for i,u in enumerate(edges) if not ((s and 3 in E[i])or (c and i==5)))
    S=np.stack(np.broadcast_arrays(*[u/M for u in edges],U[4])[:6],axis=-1)
    if s or c:
        h,a,b=S[...,0],S[...,1],S[...,3]
        if not s:a,b=a+S[...,2],b+S[...,4]
        C=6*h*a*b/((h+a)*(h+b)*(a+b))
    else:
        W=[sum(S[...,i]for i,p in enumerate(E)if j in p) for j in range(4)]
        C=3*sum(S[...,i]*(1-S[...,i]/(W[a]*W[b])) for i,(a,b) in enumerate(E))
    jac=8*l/np.pi*powers(t,k)/M**4
    return S,jac*C,jac

def soft_term(key,U):
    S,w,_=geom(key,U,True,False)
    # soft() labels leg 2 soft.
    S=S[..., [0,2,1,4,3,5]]
    arg=2/(S[...,0]/(S[...,1]*S[...,3])+S[...,2]/(S[...,1]*S[...,5])+S[...,4]/(S[...,3]*S[...,5]))
    return np.log(arg),lambda L:soft(S,L)*w[...,None]

def col_term(key,U):
    S,w,_=geom(key,U,False,True)
    h=S[...,0]
    a=S[...,1]+S[...,2]
    b=S[...,3]+S[...,4]
    f=S[...,2]/a
    d=S[...,5]
    return np.log(d*f*(1-f)),lambda M:col(h,a,b,f,np.log(d)+2*M)*(w/d)[...,None]

def corner_term(key,U):
    S,w,_=geom(key,U,True,True)
    h,a,b,d=S[...,0],S[...,1],S[...,3],S[...,5]
    t=S[...,2]/a
    def value(L,M):
        u=np.log(t)+L
        v=np.log(d)+L+2*M
        def piece(h,a,b,g):
            T,r,k=hard(h,a,b)
            def term(F,N,f):
                G=F*(r+2*qv)+N*(k+2*gv+3*Z)+2*f*pv
                V=N*(np.log(a)+np.log(b)) if g else (2*F-N)*np.log(h)+N*np.log(a)
                return T*((N if g else F)*(G-N*u*v)+N*V*u/2)
            return colors(term)
        return (w/(d*t))[...,None]*(piece(h,a,b,True)+piece(a,b,h,False)+piece(b,a,h,False))
    return np.log(d*t),value

def body(key,U):
    _,_,_,x,y,_=chart(key)
    S,w,jac=geom(key,U)
    ct=np.zeros_like(S)
    if x is not None:
        L=np.log(U[x])
        ct-=soft_term(key,U)[1](L)
    if y is not None:
        M=np.log(U[y])
        ct-=col_term(key,U)[1](M)
    if x is not None and y is not None:
        ct+=corner_term(key,U)[1](L,M)
    return S,w,ct,jac

def face(key,U,kind):
    """Constant term of the analytic-regulator integral. All rates are 2."""
    _,_,_,x,y,_=chart(key)
    both=x is not None and y is not None
    def Px(f,s):
        t,p,q=f(0),f(1),f(-1)
        a=(s/2)[...,None]
        return a*(t-a*(p-q)/4+a*a*((p+q)/2-t)/3)
    def Py(f,s):
        u=f(0)
        a=(s/2)[...,None]
        return a*(u-a*(f(1)-u)/2)
    if both:d,C=corner_term(key,U)
    if kind=='X':
        s,A=soft_term(key,U)
        val=Px(A,s)
        if both:
            M=np.log(U[y])
            val-=Px(lambda l:C(l,M),d+2*M)
        return val
    if kind=='Y':
        s,A=col_term(key,U)
        val=Py(A,s)
        if both:
            L=np.log(U[x])
            val-=Py(lambda m:C(L,m),d+2*L)
        return val
    if kind!='O' or not both:raise ValueError(kind)
    t,p,q,g=C(0,0),C(1,0),C(-1,0),C(0,1)
    u=(p-q)/2
    v=g-t
    r=(p+q)/2-t
    l=C(1,1)-p-v
    d=d[...,None]
    return (d*d/4)*(t/2-d*(u+v)/12+d*d*(2*r+l)/96)

def grid(key,n,m,powers4,kind='B'):
    _,_,_,x,y,_=chart(key)
    nodes=[]; weights=[]
    for u,p in enumerate(powers4):
        if (u==x and kind in ('X','O')) or (u==y and kind in ('Y','O')):
            nodes.append([1.]);weights.append([1.])
        else:
            order=n if isinstance(n,int)else n[u]
            if isinstance(p,str):
                from v20cm4_rule import rule
                z,w=rule(order,p)
                nodes.append(z);weights.append(w/z)
            else:
                z,w=quadrature(order)
                nodes.append(z**p);weights.append(p*w/z)
    t,g=quadrature(m if kind in ('B','X') else 1)
    nodes.append(t);weights.append(g)
    U=np.meshgrid(*nodes,indexing='ij')
    W=np.prod(np.meshgrid(*weights,indexing='ij'),axis=0)
    return [u.ravel() for u in U],W.ravel()

