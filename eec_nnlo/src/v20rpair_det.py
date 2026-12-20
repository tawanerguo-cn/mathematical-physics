"""Integrated radial determinant stencil. D and N are kept separate until u integration."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
from v20rpair import *
from v20rpair_schur import expansion2
@lru_cache(None)
def units0():
    u=1-t
    M=[[1+B+E,-B,-E,q],
       [-X*B,t+X*B+t*u*z,-t*u*z,X*a],
       [-X*E,-t*u*z,u+X*E+t*u*z,X*d],
       [-r,-A,-D,p]]
    d0=det([row[:3]for row in M[:3]])
    N=det(M)
    def cut(P,n):return F.from_dict({(0,)+m[1:]:c for m,c in P.terms() if m[0]==n})
    assert cut(d0,0)==t*u*(1+B+E)*(1+z)
    assert cut(N,0)==t*u*(1+z)*((1+B+E)*p+q*r)
    return tuple((n,j,W)for j,P in enumerate((N,d0))for n in range(1,int(P.degrees()[0])+1)if (W:=cut(P,n)))
def moments(n,w):
    U=units0();T=defaultdict(Poly)
    for k in range(w+1):
        P=n-k
        def visit(pos,degree,i,l,x,v):
            m=w-k-degree
            c=v*fall(P-4,-2,m)/factorial(m)
            for e,u in x.terms():
                T[i+l,l,k+l,int(e[1]),tuple(map(int,e[2:]))]+=c*Q(u)
            for h in range(pos,len(U)):
                n0,j,V=U[h]
                for a in range(1,m//n0+1):
                    c=fall(2-P-i if j else -3-l,-2,a)/factorial(a)
                    visit(h+1,degree+n0*a,i+j*a,l+(1-j)*a,x*V**a,v*c)
        visit(0,0,0,0,F.constant(1),fall(-3,-4,k)/factorial(k))
    return {k:u for k,u in T.items() if u}
def sizes(w=4):
    D=[sum((X**k*q for k,j,q in units0()if j==i),F.constant(0))for i in (0,1)]
    counts=[0]*(w+1)
    for i in range(w+1):
        for l in range(i+1):
            V=D[0]**l*D[1]**(i-l)
            minpow={}
            for m,c in V.terms():
                d=int(m[0])
                if d>w:continue
                sig=bytes(map(int,m[1:]))
                if minpow.get(sig,w+1)>d:minpow[sig]=d
            for d,q in Counter(minpow.values()).items():
                for k in range(d,w+1):counts[k]+=(k-d+1)*q
    return counts
if __name__=='__main__':
    print('steps',[(k,j,len(V))for k,j,V in units0()])
    print('new',sizes())
