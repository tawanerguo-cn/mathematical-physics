"""Independent all-n expansion. Use y=(1+X)x/X rather than x/X and a Schur complement."""
from v20rpair import *
@lru_cache(None)
def units():
    u=1-t
    A0=[[1+B+E,-B,-E,q],
       [-X*B,t+X*B+t*u*z,-t*u*z,X*a],
       [-X*E,-t*u*z,u+X*E+t*u*z,X*d],
       [-r,-A,-D,p]]
    d0=det([row[:3]for row in A0[:3]])
    U=(1+B+E)*det(A0)-d0*((1+B+E)*p+q*r)
    def cut(M,n):return F.from_dict({(0,)+m[1:]:v for m,v in M.terms()if int(m[0])==n})
    assert not cut(U,0) and not U.derivative(2)
    return tuple((n,l,cut(T,n))for l,T in enumerate((U,d0))for n in range(1,int(T.degrees()[0])+1))
@lru_cache(None)
def expansion2(n,w):
    # i = # shifted D factors plus # shifted K factors.  l = # shifted K only.
    # A = 3+l, c2 += l, H = 1+i.  The special integration rules are in reduction2.
    T=defaultdict(Poly)
    def rec(deg,m0,i,l,t0,P0):
        for k in range(w-deg+1):
            r0=w-deg-k
            b0=fall(-3,-4,k)*fall(n-k-4,-2,r0)/(factorial(k)*factorial(r0))
            g=P0*b0
            for ex,v in t0.terms():
                T[i,l,k+l,int(ex[1]),tuple(map(int,ex[2:]))]+=g*Q(v)
        for idx in range(m0,len(U)):
            e,j,V=U[idx]
            q,y=(l,-3)if j==0 else (i,-1)
            for v in range(1,(w-deg)//e+1):
                f=fall(y-q,-2 if j==0 else -1,v)/factorial(v)
                rec(deg+e*v,idx+1,i+v,l+(1-j)*v,t0*V**v,P0*f)
    U=units()
    rec(0,0,0,0,F.constant(1),Poly([1]))
    return {key:v for key,v in T.items()if v}

def cancel(E,m):
    U=list(E);A=list(m)
    for k,(i,j)in enumerate(order):
        mask=(1<<i)|(1<<j)
        while mask in U and A[k]:
            U.remove(mask);A[k]-=1
    return tuple(U),tuple(A)
def inputs(n):
    U={}
    for i,c,l in rays():
        if l>n:continue
        for E,w,C0,m,z0 in source_rows(i,c,n):
            e,x=cancel(E,m)
            if 7 not in e and not (5 in e and 6 in e):continue
            plus(U,(e,x,C0,w),z0)
    return {k:v for k,v in U.items()if v}
def check_cost(n):
    T=inputs(n)
    for w in range(n):
        A={(e,m)for e,m,c,z in T if z==w}
        print(w,len(A),len(set(e for e,m in A)),sum(sum(len(expansion2(n,k))for mt,sh,k,r in shifted(w,E,m,False))for E,m in A))
