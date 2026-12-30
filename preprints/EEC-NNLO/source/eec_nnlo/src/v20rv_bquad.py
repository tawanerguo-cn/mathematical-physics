"""One Mellin contour for all four colors of the remaining 1+3 boxes."""
from v20rv_banchor import *
from v20rv_fuchs import gauss
from v20rv import norm
from flint import arb
colors=['FAA','FFA','FFF','FAf']
def fastbases(b,s,N):
    D=5*b;K=-6-3*b;B0=b-1
    X=s+2;Y=2-b;alpha=D-s;beta=K+s
    def j(E):return half.hypgeom_2f1(1,E,1+B0+E)/(E+B0)
    a=j(alpha);d=j(beta)
    U=[C(1),a,d,a*d,d*d]
    W=[v*half**(X+Y)for v in U]
    V=[X+Y-i*alpha-j*beta for i,j in basis]
    def integrate(right):
        A=[Y+(i+j)*B0 if right else X-i*alpha-j*beta-(i+j)*B0 for i,j in basis]
        vals=[C(0)]*5
        for n in range(N-1,-1,-1):
            for i in range(5):
                v=W[i]+(V[i]+n)*(vals[i]/2)
                if i:
                    u=(2*vals[2] if i==4 else vals[1]+vals[2]if i==3 else vals[0])
                    v=v+u if right else v-u
                vals[i]=(v/(A[i]+n)).mid()
        return vals
    c=s.gamma()*beta.gamma()*alpha.gamma()*(s+4).rgamma()
    return [(u+v)*c for u,v in zip(integrate(False),integrate(True))]
def angular(b,s,N,z='0.5'):
    h=1+b
    eta=2*h+1
    mu=2-3*h
    out=[]
    for i in range(3):
        d=int(i==0)
        l=4*h-2+d
        r=h+int(i!=1)
        a=mu+int(i==2)
        Y=gauss(a,r,l+r-s).flip().wt(0,d-s)
        T=Y.euler(s+a-d,4*h-1,N)
        v=T.values([z],N)[z]
        v*=B(l-s,r)*C(z)**(s+a-eta-d)
        out.append(v*(h if i==1 else -1 if i==2 else 1))
    return out

def sample(b,den,num,s,N,ang=True,z='0.5'):
    W=fastbases(b,s,N+32)
    Y=angular(b,s,N,z) if ang else [C(1)]*3
    q=den(s)
    return [sum(Y[k]*sum(num[i,k,c](s)*W[i]for i in range(5))for k in range(3))/q for c in colors]

def contour(b,N=112,M=18,taps=10,c='0.5',corr=True,verbose=False,z='0.5',limit=15.5):
    den,num,_=params(b)
    y=[C(0)]*4
    t=time.time()
    signs=(1,) if b.imag==0 else (1,-1)
    nodes=[arb.legendre_p_root(M,i,weight=True)for i in range(M)]
    if limit<15.5:raise ValueError('increase the tail cutoff')
    panels=[(0,.5),(.5,1.5),(1.5,3.5),(3.5,7.5),(7.5,15.5)]
    while panels[-1][1]<limit:
        a=panels[-1][1];panels.append((a,min(2*a,limit)))
    for a,d in panels:
        for u,w in nodes:
            for sign in signs:
                s=C(c,sign*(u*(d-a)+a+d)/2)
                q=sample(b,den,num,s,N,z=z)
                for i,r in enumerate(q):
                    y[i]+=w*(d-a)/(4*C.pi())*(2*r.real if len(signs)==1 else r)
        if verbose:print(c,a,round(time.time()-t,2),[z.str(9)for z in y],flush=True)
    if corr:
        for j,nmax in [(2,5),(3,4)]:
            for n in range(1,nmax+1):
                val=[C(0)]*4
                for l in range(taps):
                    r=b*(C(0,2*l)*C.pi()/taps).exp()/128
                    s=n+j*b+r
                    q=sample(b,den,num,s,N,z=z)
                    for i,x in enumerate(q):val[i]+=x*r/taps
                if verbose:print(n,j,round(time.time()-t,2),[z.str(9)for z in val],flush=True)
                y=[a+v for a,v in zip(y,val)]
    weight=b.gamma()**2*(2*b).rgamma()*norm(b)*(C(z)*(1-C(z)))**b
    return {c:z*weight for c,z in zip(colors,y)}
if __name__=='__main__':
    ctx.prec=240
    b=C('.018')
    d,p,r=params(b)
    for s in [C('.5','.3'),C('.5','8'),C('3.05401')]:
        a=fastbases(b,s,125);q=bases(b,s,125)
        print('check',[float(abs(x/y-1)) for x,y in zip(a,q)])
        t=time.time()
        for _ in range(12):X=sample(b,d,p,s,86)
        print((time.time()-t)/12,[v.str(10) for v in X],flush=True)

