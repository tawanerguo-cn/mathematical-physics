"""Local power-log evaluation of the one-energy GPL periods at an
interior anchor k. The Frobenius constants at t=1 are beta and Gauss
functions. No sector or sphere integration, interpolation or fitting."""
from v20fourw_gauss import get,Mat,Q,root,json
from v20four_anchor import value as evalk
from v20four_sphere import R,Jet,ctx,events
from functools import lru_cache
from math import ceil,log,factorial
import time

def start(j,z,k,order):
    ctx.cap=order+1
    b=Jet([0,1]);h=1+b
    r=2 if j==1 else 1
    data=get(j)
    x,y,g,A,V,m,T=events(z,k,R(1))
    arguments=[None,R(0),R(1),-g/A,-y/A,x/A,1+y/A,-g/(1-g),1/(1-g)]
    L=z*(1-g)/(1-z)
    E=(z*(1-z)*(x*y)**2*(1-g)*{0:g,1:A,5:1-g}[j]).log()
    fac=(E*b).exp()
    ga=lambda v:(1+v*b).gamma()
    N=(1+2*b)/(1+(r+1)*b)*ga(r)*ga(2)/(ga(1)*ga(1+r))
    def S(n):
        return (1+2*b)*ga(2)*ga(n)*ga(-n)/(ga(1-n)*ga(n+1))*(n*b*L.log()).exp()
    def U(a):
        # Euler integration of b E[x^((r-1)b)/(x-a)], transformed to
        # a real Gauss series whose argument lies in (0,1).
        e=(1/(1-a))if a<0 else 1/a
        f=e if a<0 else -e
        s=1 if a<0 else r
        p=1+s*b;H=2+(r+1)*b
        t=r+1-s
        flip=e>R(1)/2
        y=1-e if flip else e
        c=1-t*b if flip else H
        v=Jet([1]);a0=v
        for l in range(max(2,ceil((ctx.dps+10)*log(10)/float(-y.log())))):
            v*=y*(p+l)/(c+l)
            a0+=v
        if flip:
            # Gauss continuation cancels the b^{-1} of each branch
            # algebraically before evaluating the two series near e=1.
            h1=(t*b*y.log()+(1-H)*e.log()).exp()
            return N*f*((H-1)*a0-H.gamma()*ga(-t)/p.gamma()*h1)/t
        return b*N*f*a0
    u=[None,(1+(r+1)*b)*N/r,-(1+(r+1)*b)*N]+[U(a)for a in arguments[3:]]
    ans={f'U{i}':v for i,v in enumerate(u)if i}
    a=u[1]+(r-1)*S(r)/r
    ans['Y6_0']=a;ans['Y6_1']=(r+1)*S(r)/r
    for t in (2,3,6):ans[f'Y6_{t}']=u[t]-a
    ans['Y10_0']=-u[2];ans['Y10_2']=-2*S(1)
    for t in (1,4,5):ans[f'Y10_{t}']=u[t]-u[2]
    for i,q,d,j0 in ((7,7,1,(1,2,3,4)),(11,8,-1,(1,2,5,6))):
        ans[f'Y{i}_0']=d*u[q]
        for t in j0:ans[f'Y{i}_{t}']=u[t]-u[q]
    return [fac*ans[name]for name in data['names']]

def primitive(p):
    # x F'=p, constants at x=0 regularized to zero. A multiplicative
    # scale has already put the matching point at x=1.
    S=[Jet([])for _ in range(len(p)+1)]
    for j in range(len(p)-1,-1,-1):
        S[j+1]+=p[j][0]/(j+1)
        S[j]=Jet((p[j]-(j+1)*S[j+1]).coeffs()[1:]).integral()
    return S
def psum(v):
    return sum(v.coeffs(),R(0))

def endpoint_inverse(data,e):
    # The homogeneous azimuthal solution, d^-b, can generate a zero
    # eigenvalue at m=0. Physical boundary constants have no component
    # in that subspace. Use the reduced resolvent there.
    h=len(data['names'])
    M=Mat(h,h)
    I=Mat([[Q(int(i==j))for j in range(h)]for i in range(h)])
    for i,k,s,v in data['angular']:
        if s==e:M[i,k]+=Q(v)
    if M.det():return M.inv(),Mat(h,h)
    f=M.charpoly().factor()[1]
    P=I
    for p,l in f:
        if p[0]==0:continue
        assert p.degree()==1
        P=P*(I+M*(p[1]/p[0]))
    P=P*P
    assert M*P==Mat(h,h) and P*P==P
    return (M+P).inv()-P,P

def half(data,letters,order,n,side,scale,constants=None,target=None):
    # Regularized integration from either t=0 or t=1 to the midpoint.
    # For t=1 constants are known in the physical coordinate 1-t.
    ctx.cap=n
    n0=len(data['names']);ids=data['letters']
    e=str(side)
    D=endpoint_inverse(data,e)
    M=Mat(n0,n0)
    for i,k,s,w in data['angular']:
        if s==e:M[i,k]+=Q(w)
    K=[]
    for u,v in zip(ids,letters):
        if u==e:K.append(Jet([1]))
        else:
            a=scale/((1-v)if side else v)
            K.append(Jet([0,-a])/Jet([1,-a]))
    initial=[]
    if constants is not None:
        B=[[p[s]for p in constants]for s in range(order+1)]
        for u in B:
            assert all(sum((R(D[1][i,j])*u[j]for j in range(n0)),R(0)).contains(0)for i in range(n0))
        # Rescale from w=1-t to local x=w/scale.
        powers=[scale.log()**l/factorial(l)for l in range(order+1)]
        U=Mat([[Q(int(i==j))for j in range(n0)]for i in range(n0)])
        initial=[[R(0)for _ in range(n0)]for p in range(order+1)]
        for l,v in enumerate(powers):
            for p in range(l,order+1):
                for i in range(n0):
                    initial[p][i]+=v*sum((R(U[i,j])*B[p-l][j]for j in range(n0)if U[i,j]),R(0))
            U=U*M
    rates=[[R(0)]*(n0*len(ids))for _ in range(order+1)]
    mid=[];system=[]
    for i,k,s,c in data['angular']:system.append((i,k,ids.index(s),R(c)))
    # At fixed b^p all dlog primitives are obtained in one pass.
    f=[[Jet([])]for _ in range(n0)]
    for p in range(order+1):
        if target is not None:initial.append([a-psum(z[0])for a,z in zip(target[p],f)])
        for i in range(n0):f[i][0]+=initial[p][i]
        mid.append([psum(v[0])for v in f])
        start=ids.index(e)*n0
        for i in range(n0):
            rates[p][start+i]+=sum((R(D[0][i,k])*initial[p][k]for k in range(n0)if D[0][i,k]),R(0))
        if p==order:break
        T={}
        for j,a in enumerate(K):
            for i,v0 in enumerate(f):
                val=primitive([a*v for v in v0])
                T[j,i]=val
                rates[p+1][j*n0+i]+=psum(val[0])
        g=[[Jet([])for _ in range(p+2)]for _ in range(n0)]
        for i,l,j,c in system:
            for u,h in enumerate(T[j,l]):g[i][u]+=c*h
        f=g
    return rates,mid

def periods(j,z,k,order=4,n=160,details=False):
    data=get(j)
    letters=[evalk(s,k,z)for s in data['letters']]
    rho=min([1.]+[float(abs(1-t))for t in letters if not(t-1).is_zero()])
    mid=R(1)/(1+R(rho))
    cap=max(n,ceil(n*log(.68)/log(float(mid))))
    C=start(j,z,k,order)
    a,v=half(data,letters,order,cap,1,1-mid,constants=C)
    b,w=half(data,letters,order,cap,0,mid,target=v)
    ctx.cap=order+1
    res=[Jet([y-x for x,y in zip(u,t)])for u,t in zip(zip(*a),zip(*b))]
    if details:return res,[Jet(list(z0))for z0 in zip(*v)],mid
    return res

if __name__=='__main__':
    ctx.dps=64
    for j in (0,1,5):
        st=time.time()
        p,s,w=periods(j,R(1)/2,R(2)/5,details=True)
        print(j,w,len(p),[float(p[0][i])for i in range(5)],time.time()-st,flush=True)
