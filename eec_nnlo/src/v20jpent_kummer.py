"""Angular Lauricella integral on sum X=1, reduced by three contiguous Kummer systems."""
from v20jpent_tri import *
from itertools import product
X0=(0,)*6
def ej(i,n=1):return tuple(n if i==k else 0 for k in range(6))
def shiftx(a,v=X0,k=1):
    return {(add(w,v),i):x*k for (w,i),x in a.items()if x and k}
def sumx(*xs):
    y={}
    for x in xs:
        for k,v in x.items():put(y,k,v)
    return {k:v for k,v in y.items() if v}
def proj(j):return ((1,0,-3),(1,-3,0),(-2,0,0))[j] # X=(r,y,x)
def ci(a):return s.Matrix([[a,-a],[1+a,-1-a]])
@lru_cache(None)
def connection(j):
    Cs=[kron(kron(s.eye(2**k),ci(a)),s.eye(2**(2-k))) for k,a in enumerate(proj(j))]
    M=s.eye(8)+sum(Cs,s.zeros(8));J=[*map(s.Matrix,Cs),s.zeros(8),s.zeros(8),s.zeros(8)]
    for i,I in enumerate(product((0,1),repeat=3)):
        if sum(I)==1:idx=3+I.index(1)
        elif sum(I)==2:idx=I.index(0)
        else:continue
        J[idx][i,:]-=M[i,:]
    return M,J
def regular_gamma(arg,den):
    return reg(gamma(tuple((1,k)for k in arg),tuple((1,k)for k in den))[1])
@lru_cache(None)
def angular0(j):
    # t=1-r, x=t*(1-u), y=t*u. At t=0 then u=0, let r be the hard branch.
    # Uhard = gamma(1+b) gamma(1+A*b) / gamma(1+(1+A)*b).
    A,M,Z=proj(j)
    rows=[]
    U=regular_gamma((1,A),(1+A,))
    for i,I in enumerate(product((0,1),repeat=3)):
        a,c,d=I
        if i==7:
            rows.append([s.S.Zero]*(N+1));continue
        if not a:
            rows.append(U);continue
        # Coefficient from the scale T~1/t, plus a second collision scale T~1/(tu).
        B=regular_gamma((1,1+A+Z),(1+A,1+Z))
        C=regular_gamma((1,1),(-A,-Z,-M))
        row=[]
        for k in range(N+1):
            y=s.Rational(1+A,A)*U[k]-B[k]/A*(s.Rational(1+Z,1+A+Z)if d else 1)
            if d:y-=C[k]/(1+A+Z)
            row.append(s.expand(y))
        rows.append(row)
    # The highest component is absent in convergent observables. The residue constraint is exact.
    init=[s.Matrix(v)for v in zip(*rows)]
    C=regular_gamma((1,1),(-A,-Z,-M))
    assert all(not s.expand((connection(j)[0]*v)[7]-C[k])for k,v in enumerate(init))
    return init
@lru_cache(None)
def kum(A,n,g):
    # Return (T-degree,binary component)->rational function for M(-A*b-n;1+b-g;X_i*T).
    h=1+b;a=-A*b
    if g:
        row={}
        C=ci(A)
        for (k,i),v in kum(A,n,0).items():
            put(row,(k,i),v*(1+k/b))
            for j in (0,1):put(row,(k,j),v*R(C[i,j]))
            if i:put(row,(k+1,i),v/b)
        return {k:v for k,v in row.items()if v}
    if n< -1:
        row={};d=a-n-1
        for key,v in kum(A,n+2,0).items():put(row,key,v*(h-d)/d)
        for (k,i),v in kum(A,n+1,0).items():
            put(row,(k,i),v*(2*d-h)/d);put(row,(k+1,i),v/d)
        return {k:v for k,v in row.items()if v}
    if n==-1:return {(0,1):R(1)}
    if n==0:return {(0,0):R(1)}
    row={};a-=n-1
    for (k,i),v in kum(A,n-1,0).items():
        put(row,(k,i),v*(h-2*a)/(h-a));put(row,(k+1,i),-v/(h-a))
    for key,v in kum(A,n-2,0).items():put(row,key,v*a/(h-a))
    return {k:v for k,v in row.items()if v}
@lru_cache(None)
def larget(j,k,i):
    # Boundary constant from T^(k+b) exp(-T) product W_i / Gamma(1+b).
    I=tuple((i>>t)&1 for t in (2,1,0))
    m=k-3+sum(I)
    if m<0:return {}
    tab={}
    for a in range(m+1):
        for d in range(m+1-a):
            ind=(a,d,m-a-d);coeff=R(1)
            for A,i0,r in zip(proj(j),I,ind):
                if not i0:coeff*=-A*b
                for l in range(r):
                    coeff*=(1-i0+(1+A)*b+l)*(1-i0+A*b+l)/(1+l)
            if not coeff:continue
            P=tuple(q-1-r for q,r in zip(I,ind))+(0,0,0)
            for col,w in enumerate(connection(j)[0][7,:]):
                if w:put(tab,(P,col),coeff*R(w))
    return tab
@lru_cache(None)
def L(j,k,i):
    if not k:return {(X0,i):R(1)}
    M=connection(j)[0]
    if i==7:
        row=shiftx(larget(j,k,7),k=b/k)
        return sumx(row,*(shiftx(L(j,k,d),k=-R(M[7,d])*b/k)for d in range(7)if M[7,d]))
    I=tuple((i>>t)&1 for t in (2,1,0))
    D=X0 if i==0 else ej(I.index(1)+3,-1)if sum(I)==1 else ej(I.index(0),-1)
    rows=[shiftx(larget(j,k-1,i),k=-b)]
    for d,w in enumerate(M[i,:]):
        v=b*R(w)+(k-1 if d==i else 0)
        if v:rows.append(shiftx(L(j,k-1,d),k=v))
    return shiftx(sumx(*rows),D)
@lru_cache(None)
def angular(j,g,ns):
    # Return angular functions stripped of energy powers (xyr)^b, including Gram^(-g).
    h=1-g;sh=proj(j)
    k=2*h+sum(ns)
    num=((h,1),)+tuple((h+n,1+A)for n,A in zip(ns,sh))+((1,1),)
    den=((h,1),)*3
    v,G=gamma(num,den)
    v*=dimension(g)/b
    if k<=0:
        for u in range(1,1-k):v*=-u
    else:
        for u in range(1,k):v/=u
    src=[kum(a,n,g)for a,n in zip(sh,ns)]
    out=[]
    for ((c,i),z0),((d,l),z1),((e,m0),z2) in product(*(t.items()for t in src)):
        z=z0*z1*z2
        vector=(c-g,d-g,e-g,0,0,0);n=c+d+e+h;idx=4*i+2*l+m0
        if k<=0:row=larget(j,n,idx);z*=b
        else:row=L(j,n,idx)
        out.append(shiftx(row,vector,z*v))
    y=sumx(*out)
    if any(i==7 for _,i in y):
        x,z=s.symbols('x z');u=1-x-z
        err=0
        for (pw,i),v in y.items():
            if i!=7:continue
            def pol(q):return sum(s.Rational(str(c))*B**i for i,c in enumerate(q.coeffs()))
            err+=s.prod(t**l for t,l in zip((x,z,u,1-x,1-z,1-u),pw))*pol(v.u)/pol(v.v)
        assert not s.cancel(err),s.factor(err)
        y={q:c for q,c in y.items()if q[1]!=7}
    return y,G
if __name__=='__main__':
    for j in range(3):
        print('det',j,angular0(j)[0],flush=True)
        for g,p,q,f in [(0,-1,0,0),(0,-1,1,-1),(0,0,0,-1),(1,-1,0,0),(1,-1,0,1),(1,-1,0,2),(1,0,0,-1),(1,0,0,0),(1,0,0,1),(1,1,0,-1),(1,1,0,0),(1,2,0,-1),(0,-1,0,-1)]:
            out,G=angular(j,g,(p,q,f))
            print(g,p,q,f,len(out),min((z.val()for z in out.values()),default=0),flush=True)


