"""Exact terminal de Rham reduction over Q[z,1/z,1/(z-1),1/(z+1),1/(1+z+z^2)].
Word 0,1,2,3,4 denotes dz/z, dz/(z-1), dz/(z+1), dlog(1+z+z^2), dz/(1+z+z^2).
"""
from v20edgeH import *
from flint import fmpq_poly as Poly
from collections import Counter
p=Poly([0,1])
fac=(p,p-1,p+1,p*p+p+1)
K0=tuple([(0,1,0),(0,1,1),(0,1,2),(1,2,3),(1,0,3)])
def unit():return defaultdict(Q)
def add0(D,h,w):
    if not w:return
    t=D.get(h,0)+w
    if t:D[h]=t
    elif h in D:del D[h]
def scale(D,V,w):
    for h,z in V.items():add0(D,h,w*z)
def polyfact(u):
    num=Poly([1]);den=Poly([1]);degs=[]
    for f,k in zip(fac,u):
        if k>0:num*=f**k
        if k<0:
            g=f**(-k);den*=g;degs.append((f,g,-k))
    return num,den,degs
@lru_cache(None)
def apart(u):
    num,den,degs=polyfact(u)
    o={}
    for j,a in enumerate((num//den).coeffs()):
        if a:o[5,j]=a
    for f,g,m in degs:
        h,t,_=(den//g).xgcd(g)
        assert h==1
        b=num*t%g
        i=fac.index(f)
        for n in range(m,0,-1):
            b,r=divmod(b,f)
            if r[0]:o[i,n]=r[0]
            if r[1]:
                assert i==3
                o[4,n]=r[1]
    return o
def exp_key(h):
    i,n=h;u=[0]*4
    if i==5:u[0]=n
    else:
        u[min(i,3)]=-n
        if i==4:u[0]=1
    return tuple(u)
@lru_cache(None)
def times_kernel(h,j):
    u=list(exp_key(h));u[K0[j][2]]-=1
    if j!=3:return apart(tuple(u))
    y=apart(tuple(u)).copy()
    u[0]+=1;scale(y,apart(tuple(u)),Q(2))
    return y
@lru_cache(None)
def primitive(h):
    """f_h = derivative(P) + sum_j c_j K_j."""
    i,n=h
    if i==5:return ({(5,n+1):Q(1,n+1)},{})
    if n==1:
        if i<3:return ({},{i:Q(1)})
        if i==3:return ({},{4:Q(1)})
        return ({},{3:Q(1,2),4:Q(-1,2)})
    if i<3:return ({(i,n-1):Q(1,1-n)},{})
    if i==4:
        A,B=primitive((3,n))
        D={(3,n-1):Q(1,2*(1-n))};L={}
        scale(D,A,Q(-1,2));scale(L,B,Q(-1,2))
        return D,L
    # Integral of ((z+1/2)^2 +3/4)^(-n).
    v=Q(2,3*(n-1));D={(4,n-1):v,(3,n-1):v/2};L={}
    A,B=primitive((3,n-1))
    scale(D,A,v*(2*n-3));scale(L,B,v*(2*n-3))
    return D,L
@lru_cache(None)
def localkernel(i,side,n):
    """Coefficient of y^n dy in a letter, z=y or z=1-y."""
    if i<3:
        a=(0,1,-1)[i]
        if side==a:return Q(int(n==-1))
        if n<0:return Q(0)
        return Q((-1)**n,(-a)**(n+1)) if not side else Q(-1,(1-a)**(n+1))
    if n<0:return Q(0)
    if i==3:
        if side:return 3*localkernel(4,side,n)-2*localkernel(4,side,n-1)
        return localkernel(4,0,n)+2*localkernel(4,0,n-1)
    if side:
        if not n:return Q(-1,3)
        return localkernel(4,side,n-1)-localkernel(4,side,n-2)/3
    if not n:return Q(1)
    return -localkernel(4,0,n-1)-localkernel(4,0,n-2)
@lru_cache(None)
def endpoint(w,side,n,k=0):
    """Coefficient of y^n log(y)^k, as a combination of endpoint words."""
    if k>len(w)or n<0:return {}
    if not w:return {():Q(1)}if n==k==0 else {}
    if n==0 and k==0:return {w:Q(1)}if side else {}
    i=w[0];q=w[1:];T={}
    if not n:scale(T,endpoint(q,side,0,k-1),localkernel(i,side,-1)/k)
    else:
        for l in range(-1,n):
            x=localkernel(i,side,l)
            if x:scale(T,endpoint(q,side,n-1-l,k),x/n)
        scale(T,endpoint(w,side,n,k+1),Q(-k-1,n))
    return T
@lru_cache(None)
def endpoint_product(h,w):
    i,n=h
    D={}
    for side in (0,1):
        sign=1 if side else -1
        if i==side:
            scale(D,endpoint(w,side,n),Q(sign*(-1 if side else 1)**n))
        else:
            v=prod((f(side)**k for f,k in zip(fac,exp_key(h))if k),start=Q(1))
            scale(D,endpoint(w,side,0),sign*v)
    return D
@lru_cache(None)
def integral(h,w):
    prim,res=primitive(h);out={}
    for i,c in res.items():add0(out,(i,)+w,c)
    for g,a in prim.items():
        scale(out,endpoint_product(g,w),a)
        if w:
            for k,r in times_kernel(g,w[0]).items():scale(out,integral(k,w[1:]),-a*r)
    return out
def expanded(D,C,A,Z,N=6):
    K=Set(D);g=ring().gens()[1]
    labels=[K.lookup[fkey(u)]for u in (g,g-1,g+1,g*g+g+1)]
    M=[D[K.keys[i]]for i in labels]
    exps=list(A)
    B=[Mat([Y.tolist()[j]for Y in A.values()])for j in range(N+1)]
    parts=[apart(tuple(e[i]for i in labels))for e in exps]
    def rec(w,Y):
        r=N-len(w)
        for j in range(r+1):
            cols=[k for k,t in enumerate(Z.w)if t==r-j]
            if not cols or not B[j]:continue
            E=B[j]*columns(Y,cols)
            for a,k in enumerate(cols):
                V={}
                for i,T in enumerate(parts):
                    if E[i,a]:scale(V,T,E[i,a])
                if V:yield w,k,V
        if r:
            for i,U in enumerate(M):
                V=U*Y
                if V:yield from rec((i,)+w,V)
    yield from rec((),C)
def reduce(swap=0,order=(0,4,3,2,1),show=False):
    D,C,A,Z=stored(swap,order,show)
    R=defaultdict(dict);n=0;terms=0
    for w,k,V in expanded(D,C,A,Z):
        n+=1;terms+=len(V)
        for h,c in V.items():scale(R[k],integral(h,w),c)
    if show:print('words',n,terms,'out',sum(len(q)for q in R.values()),flush=True)
    return {(w,k):t for k,F in R.items()for w,t in F.items()}
def combine(parts):
    R={}
    for p in parts:scale(R,p,Q(1))
    return R
def counts(R):
    Z=mzv(7)
    return Counter((len(w)+Z.w[k],max(w,default=-1))for w,k in R)
def save():
    Z=mzv(7)
    out={}
    for i in (0,1):
        E=reduce(i,show=True)
        print('sector',i,counts(E),flush=True)
        scale(out,E,Q(1))
    print('total',counts(out),flush=True)
    rec=dict(word_convention='outermost first, 0=dz/z, 1=dz/(z-1), 2=dz/(z+1), 3=dlog(1+z+z^2), 4=dz/(1+z+z^2); tangential endpoints 0+,1-.',
             basis=[str(z)for z in Z.basis],
             terms=[[str(v),k,list(w)]for (w,k),v in sorted(out.items())])
    (results/'v20edgeH_gpl.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':save()
