"""Exact joint angle/radial kernels of the 52 singlet five-body products.
The angular variable is the orientation of the two squeezed recoil daughters
about K. r is the detector-energy variable of v20sing_radial.py."""
from v20sing_radial import Q,RAW,ROOT,permute,sphere,dot,ang,combinations,lru_cache,prod,mp,json
from flint import fmpq_mpoly_ctx,fmpq_poly as Poly
from singlet_born import numerator
from math import comb
import time,sys
ring=fmpq_mpoly_ctx.get(('w','r'))
w,r=ring.gens()
one=ring.constant(1)
T=1+w*w
def shape(z,bx,kx,ky,L,tan):
    A=sphere(Q(0),Q(0));B=sphere(bx,Q(0));K=sphere(kx,ky)
    Z=ang(A,B);P=Z*(1-z)/(z*(1-Z))
    if not (0<P<1 and 0<L<1):raise ValueError('interior required')
    H=1-P;d=1-z*H;e=1-L**2
    F=(1+r)*(1+d*r)
    S=z*H**2*r
    U=d*H*r*(1+r)
    W=H*(1+d*r)
    M=P*F
    # Orthogonal rational stereographic frame around K.
    h=1+kx*kx+ky*ky
    a=[1-2*kx*kx/h,-2*kx*ky/h,-2*kx/h]
    b=[-2*kx*ky/h,1-2*ky*ky/h,-2*ky/h]
    t=(1-tan*tan)/(1+tan*tan)
    s=2*tan/(1+tan*tan)
    assert dot(a,b)==dot(a,K)==dot(b,K)==0
    C=tuple(K[i]*t*T+s*(a[i]*(1-w*w)+b[i]*2*w)for i in range(3))
    assert dot(C,C)==T**2
    def masses(D,G):
        def R(n):
            f=(1-L)**2*(n*t)/2-e/2
            u=(1+L*L-n*e*t)/2
            return G*(u*T-L*n*dot(D,C)-dot(D,K)*f*T)/2
        return R(1),R(-1),G*e*ang(D,K)*T
    A3,A4,A5=masses(A,U);B3,B4,B5=masses(B,W)
    C5=M*e*(1-t)*T/2;D5=M*e*(1+t)*T/2
    real=(S*T,A3,A4,A5,B3,B4,B5,M*(1-e)*T,C5,D5)
    born=(S*T,U*(T-dot(A,C))/2,U*(T+dot(A,C))/2,W*(T-dot(B,C))/2,W*(T+dot(B,C))/2,M*T)
    assert sum(real)==sum(born)==F*T
    return dict(P=P,H=H,F=F,e=e,real=real,born=born,k=(A5,B5,C5,D5),C=C)

def real_terms(s):
    @lru_cache(None)
    def ip(i,j):
        return sum((p*(int(bool(i&1<<a)and bool(j&1<<b))+int(bool(j&1<<a)and bool(i&1<<b)))
                    for p,(a,b) in zip(s,combinations(range(5),2))),ring.constant(0))
    for sign,m,sig,den in RAW['diagrams']:
        num=sum(c*prod(ip(m[i],m[j]) for i,j in term)
                for c,term in RAW['kernels'][','.join(map(str,sig))])
        yield sign*num,8*prod(ip(i,i)/2 for i in den)

def subtraction(s,k):
    a,b,c,d,e,f=s
    i,j,m,n=k
    soft=4*(b*j*n-c*j*m-d*i*n+e*i*m)
    for sig,X,Y,V,U in [(1,b,c,d,e),(-1,d,e,b,c),(-1,c,b,e,d),(1,e,d,c,b)]:
        yield sig*soft*numerator(a,X,Y,V,U,f),a*f*(X+Y+f)*(a+X+V)*i*j*m*n

def combined(data,channel):
    order,mult={'same':((0,1,2,3,4),2),'cross':((0,2,1,3,4),4),'qg':((0,4,2,3,1),4)}[channel]
    rows=list(real_terms(permute(data['real'],order)))
    if channel!='qg':
        rows.extend(subtraction(permute(data['born'],order[:4]),[data['k'][i]for i in order[:4]]))
    D=one
    for a,b in rows:D*=b//D.gcd(b)
    N=sum(a*(D//b) for a,b in rows)
    W=mult*data['H']**5*data['P']*data['e']/128
    N*=r**2*W*T;D*=data['F']
    g=N.gcd(D)
    return N//g,D//g

def polynomial(F,i):
    return Poly([0]) if not F else Poly([sum(c for (a,b),c in F.terms()if a==i and b==j)
                                         for j in range(int(F.degrees()[1])+1)])
def example():
    return tuple(Q(s)for s in ['1/2','1/2','2/3','1/3','2/5','3/4'])
if __name__=='__main__':
    data=shape(*example())
    for channel in ('same','cross','qg'):
        t0=time.perf_counter()
        N,D=combined(data,channel)
        print(channel,N.degrees(),D.degrees(),len(N),len(D),flush=True)
        for p,n in D.factor()[1]:
            if p.degrees()[0]:
                c,b,a=[polynomial(p,i)for i in range(3)]
                delta=4*a*c-b*b
                print('  ',p.degrees(),n,'disc',[(u.degree(),v)for u,v in delta.factor()[1]],flush=True)
        print('time',time.perf_counter()-t0,flush=True)
