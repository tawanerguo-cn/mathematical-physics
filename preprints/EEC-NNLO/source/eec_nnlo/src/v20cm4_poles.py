"""Auxiliary a-poles of int K R4**a from two independent projections.
These are *not* epsilon poles. No H4 finite part from pole cancellation.
"""
from math import factorial
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_run import *
from v20virt_ct import moment,Z as z2,V as z3,F,N,f,G,D,v,expressions
import sympy as sp

def splitting():
    """Collinear minus overlap. FP in x removes the two pure end monomials."""
    def integ(poly):
        def j(i,k):
            return sum(a*(moment(t,i,k) if t!=-2 else moment(-1,k,i))for t,a in poly)
        return (j(0,0),j(1,0),j(0,1),j(2,0),j(1,1),j(0,2))
    I,L,M,A,B,C=integ([(-2,2),(0,-1),(1,-1)])
    li=-4*z3-sum((z2+moment(n,0,1))/(n+1)for n in range(2))
    q0=I*(F*G+F*(5*N-2*F)*z2)+v*((F-N/2)*L+N*M/2)+F*(2*F-N)*B+2*F*(F-N)*li+F*(N-F)
    q1=F*(N*M+(2*F-N)*L)
    q=(q1,q0+F*(N*(B+C)+(2*F-N)*(A+B)))
    I,L,M,A,B,C=integ([(-1,1),(-2,1),(0,-2),(1,1),(2,-1)])
    g0=N*(I*(G+3*N*z2)+v*(L+M)/2+N*B)+N*(N-2*f)/6
    g=(N*N*(L+M),g0+N*N*(A+2*B+C))
    I,L,M,A,B,C=integ([(0,1),(1,-2),(2,2)])
    beta=(11*N-4*f)/3
    p0=f*(I*(D+(8*F-5*N)*z2-2*(3*F-beta)+N-2*F+(N+4*f)/9)+v*(L+M)/2+N*B)
    p=(f*(N*(L+M)-(3*F-beta)*I),p0+f*(N*(A+2*B+C)-(3*F-beta)*(L+M)))
    cols=expressions()
    return {key:tuple(sp.expand(s)for s in (*y,cols[key]))for key,y in zip('qgp',(q,g,p))}

@lru_cache(None)
def split_funcs():
    return [sp.lambdify((F,N,f,G,D,v),tuple(e.subs({z2:Z,z3:1.2020569031595943,sp.Symbol('Z4'):np.pi**4/90})for e in row),'numpy') for row in splitting().values()]

def dalitz(h,a,b,m):
    m1,m2,m3,mv=m
    q,g,p=split_funcs()
    t,r,s=hard(h,a,b)
    l,x,y=np.log(h),np.log(a),np.log(b)
    def val(F,N,f):
        W=F*(r+2*qv)+N*(s+2*gv)+f*2*pv
        B=F*(r+4*qv)+N*s
        U=W+3*N*Z
        def edge(L,d,color):
            return np.stack(np.broadcast_arrays(-N,-N*L,U-N*(L**2+m1)/2,
                U*L-N*(L**3/6+L*m1/2+m2/4),
                U*(L**2/2+m1)+N*(-L**4/24+mv+(d*d-L*L/4)*m1-L*m2/4-m3/12)),axis=-1)*color
        pol=edge(l,(x-y)/2,2*F-N)+edge(x,(l-y)/2,N)+edge(y,(l-x)/2,N)
        for fn,V in [(q,(2*F-N)*l+N*x),(q,(2*F-N)*l+N*y),(g,N*(x+y)),(p,N*(x+y))]:
            for i,A in enumerate(fn(F,N,f,W,B,V)):
                pol[...,i+2]+=A
        return t[...,None]*pol
    return colors(val)
def input_moments(n):
    # Six strict orderings (d,t*d,t*u*d) of Dalitz masses, two related by conjugation.
    x,w=quadrature(n)
    t,u=np.meshgrid(x**5,x**5,indexing='ij')
    d=1/(1+t*(1+u))
    meas=np.outer(5*w*x**4,5*w*x**4)*t*d**3
    h,a,b=d,t*d,u*t*d
    C=6*h*a*b/((h+a)*(a+b)*(b+h))
    m=list(map(float,json.loads((DEST/'v20virt_ct.json').read_text(encoding='utf8'))['soft_constants']))
    total=dalitz(h,a,b,m)+dalitz(a,b,h,m)+dalitz(b,h,a,m)
    return np.einsum('ij,ijlk->lk',2*C*meas,total)

def polebox(key,U,kind):
    _,_,_,x,y,_=chart(key)
    both=x is not None and y is not None
    result=np.zeros((len(U[0]),5,6))
    def mono(r,d,basis,sign):
        n=sum(basis)+len(basis)
        v=sign*np.prod([(-1)**j*factorial(j) for j in basis])*r/(2**n)
        for i in range(n+1):
            result[:,4-n+i,:]+=v*(d**i/factorial(i))[...,None]
    def linear(F,d,sgn):
        t=F(0)
        mono(t,d,[0],sgn)
        mono(F(1)-t,d,[1],sgn)
    def quadratic(F,d,sgn):
        r,t,s=F(0),F(1),F(-1)
        mono(r,d,[0],sgn)
        mono((t-s)/2,d,[1],sgn)
        mono((t+s)/2-r,d,[2],sgn)
    if both:d,C=corner_term(key,U)
    if kind=='X':
        l,A=soft_term(key,U)
        quadratic(A,l,1)
        if both:
            M=np.log(U[y])
            quadratic(lambda v:C(v,M),d+2*M,-1)
    elif kind=='Y':
        l,A=col_term(key,U)
        linear(A,l,1)
        if both:
            L=np.log(U[x])
            linear(lambda v:C(L,v),d+2*L,-1)
    elif kind=='O' and both:
        t,p,q,g=C(0,0),C(1,0),C(-1,0),C(0,1)
        for z,base in [(t,[0,0]),((p-q)/2,[1,0]),(g-t,[0,1]),((p+q)/2-t,[2,0]),(C(1,1)-p-g+t,[1,1])]:
            mono(z,d,base,1)
    else:raise ValueError(kind)
    return result

def contour(n,m,p):
    start=time.perf_counter()
    cells=[]
    for key in CHARTS:
        _,_,_,x,y,_=chart(key)
        q=np.zeros((5,6))
        for kind,go in [('X',x is not None),('Y',y is not None),('O',x is not None and y is not None)]:
            if not go:continue
            U,W=grid(key,n,m,[p]*4,kind)
            for i in range(0,len(W),16384):
                sl=slice(i,i+16384)
                q+=np.einsum('i,ijk->jk',W[sl],polebox(key,[u[sl] for u in U],kind))
        cells.append(q)
    return dict(orders=[n,m],p=p,seconds=time.perf_counter()-start,cells=np.array(cells).tolist(),
                total=np.sum(cells,axis=0).tolist())

def main():
    inputs=[]
    for n in [32,56,88]:
        X=input_moments(n)
        inputs.append(dict(n=n,dalitz=X.tolist(),debit_residual=(X[-1]-debit()).tolist()))
        print(n,X,'ct residual',X[-1]-debit(),flush=True)
    assert max(abs(X[-1]-debit()))<1.e-5
    d=dict(scope='Auxiliary a powers from R4^a (not epsilon), C moment in Born units',
           columns=COLUMNS,powers=list(range(-4,1)),inputs=inputs,
           splitting={k:list(map(str,q))for k,q in splitting().items()},contours=[])
    for n,m,p in [(14,7,2.4),(22,9,2.95),(28,11,3.1)]:
        r=contour(n,m,p)
        a=np.array(r['total'])
        r['delta_poles']=(a[:-1]-X[:-1]).tolist()
        print(n,'contour',a,'pole delta',a[:-1]-X[:-1],flush=True)
        d['contours'].append(r)
        save(DEST/'v20cm4_poles.json',d)
if __name__=='__main__':main()

