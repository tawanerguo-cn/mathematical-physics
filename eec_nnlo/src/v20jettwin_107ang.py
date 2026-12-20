"""The two-pole recoil-pair shape. Integer numerators in X,U,V.
U,V are the ordered roots of UV=XY-Z, U+V=1-W.
"""
from v20jettwin_fraction import *

def raw107():
    J,T=group(107)
    ring=Ctx.get(('X','u','v','p','d','L','R','b'))
    x,u,v,p,d,l,r,b=ring.gens()
    w=1-u-v;c=1-x
    y=u+v-u*v-x;z=(u-x)*(x-v)
    P=x*w+u*v;Qp=u+v-x
    G=2*z*u*v*c**2
    # M = adjugate of the Gram matrix of (P,p_0,p_1), times (1-X)^2.
    a=-z**2;g=y*z;e=x*c*z
    f=-y**2;i=(x*y-2*z)*c;j=-(x*c)**2
    def bil(m,n):
        h,k,t=m;l,r,s=n
        return (a*h+g*k+e*t)*l+(g*h+f*k+i*t)*r+(e*h+i*k+j*t)*s
    N=(1,p,d)
    S=(P*l+c*Qp*r+w*c,P*l,c*Qp*r)
    mean=bil(N,S);var=bil(N,N)*bil(S,S);comp=(1-p-d)*G-mean
    @lru_cache(None)
    def nsolve(k,l):
        H=ring.constant(0)
        if k>=2:H+=comb(k,2)*mean**(k-2)*comp**l
        if l>=2:H+=comb(l,2)*mean**k*comp**(l-2)
        if k*l:H-=k*l*mean**(k-1)*comp**(l-1)
        return (mean**k*comp**l*(1+2*b)+var*H)*G**(3-k-l)
    @lru_cache(None)
    def pre(D):
        a,f,i,j,k=D;g=-1-sum(D)
        # Common factor c^-1 P^-1 Qp^-1 w^-1.
        assert min(a,f+1,i+1,j+1,k+1,a+f+1,i+j+1,g,1-a-f-g)>=0
        return l**a*(1-l)**(f+1)*r**(i+1)*(1-r)**(j+1)*P**(a+f+1)*Qp**(i+j+1)*w**(k+1)*z**g*c**(1-a-f-g)
    terms=defaultdict(lambda:ring.constant(0))
    for ci,j0,X,D,t,den in T:
        z0,m=geo(X,D)
        terms[ci,m[2],m[3]]+=pre(tuple(D))*Q(t,den)*b**j0*p**m[0]*d**m[1]
    for ci in sorted({t[0]for t in T}):
        z0=sum((nsolve(k,l)*vv for (a,k,l),vv in terms.items()if a==ci),ring.constant(0))
        yield ci,z0
if __name__=='__main__':
    tic=perf_counter()
    for c,z in raw107():
        print(c,len(z),z.degrees(),len({tuple(m[3:7]) for m in z.monoms()}),round(perf_counter()-tic,2),flush=True)
