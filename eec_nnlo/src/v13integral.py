"""Dimensionally continued extension on the disjoint collinear stratum."""
from v13cs import parts,projection,mp,series,pts,root,json,names
from v13double import samples,basis
from v13local import bump
from scipy.special import beta,hyp2f1
from scipy.integrate import quad
import numpy as np
from functools import lru_cache
@lru_cache(None)
def dual():
    return mp.matrix([basis(*v) for v in samples])**-1
def value(b,F,N,f,T,H,A):
    q,g,p,r,t,d,v=parts(b)
    def edge(i,j):return (N,A) if 2 in (i,j) else (2*F-N,H)
    D=[F*q,F*q,N*g+f*p]
    C=[F,F,N]
    E=[2*c+b*h for c,h in zip(C,D)]
    M=[(F-N/2)*(2+b*r)+N/2*(1+b*t)]*2+[N*(mp.mpf('1.5')+b*d)+f*b*v]
    w=0
    for i,j,k in ((0,1,2),(1,0,2),(0,2,1),(1,2,0),(2,0,1),(2,1,0)):
        a,x=edge(i,j);c,y=edge(i,k)
        # C_i * sum over spectators, so no division by Casimirs
        L=(c*y*E[j]+a*x*M[j])/2
        w+=(C[i]-b*D[i]/2)*E[j]*T-(1+mp.pi*b/(3*mp.sinpi(b)))*L
    return w*(mp.exp(-mp.euler*b)/mp.gamma(1+b))**2
def raw(z,e):
    m=projection(z,e)
    args=m((0,0,0)),m((1,0,0)),m((0,1,0))
    a=dual()*mp.matrix([value(-e,*map(mp.mpf,v),*args) for v in samples])
    check=(mp.mpf(4)/3,mp.mpf(3),mp.mpf(5)/2)
    assert abs(sum(k*t for k,t in zip(basis(*check),a))-value(-e,*check,*args))<mp.mpf('1e-29')
    return list(a)
def angle(z):
    mp.dps=42;Z=mp.mpf(str(z))
    f=lambda e:raw(Z,e)
    a=series(f,18,'.017')
    d=series(f,24,'.012')
    err=np.max(abs(a-d)/(1+abs(d)))
    print(z,err,d[:,0],flush=True)
    def reg(e):
        b=-e
        q,g,p=parts(b)[:3]
        t=-b*b*(mp.exp(-mp.euler*b)/mp.gamma(1+b))**2*projection(Z,e)((0,0,0))
        return [t*q*q,t*2*q*g,0,t*2*q*p,0]
    v=series(reg,16,'.012')
    r=pts('v10match')[z]['colors']
    w=np.array([r[k]['independent'] for k in names],float)
    return dict(coeff=d.tolist(),scaled_change=float(err),regular=v.tolist(),regular_vs_minus_v10=float(np.max(abs(v+w)/(1+abs(w)))))
def check():
    # direct y integral of the azimuth and fraction averaged kernel
    from v13cs import vertex
    out=[]
    for b in (.21,.42):
        B=beta(1+b,1+b);c=np.array([1.,1.,0.])
        D=np.array(list(map(float,parts(mp.mpf(b))[:3])))
        def yint(y):
            F=B*hyp2f1(1,1+b,2+2*b,1-y) if y>.1 else beta(b,1+b)*hyp2f1(1,1+b,1-b,y)-np.pi/np.sin(np.pi*b)*y**b/(1-y)**(1+2*b)
            return 2*c*F+B*np.array([(b-3)/2,-2+(1+b)/(6+4*b),1-1/(3+2*b)])
        def integrate(alpha):
            return np.array([quad(lambda t:(1-(t**(1/b))*alpha)**(1+2*b)*yint((t**(1/b))*alpha)[i],0,1,epsabs=2e-12,epsrel=3e-13)[0]*alpha**b/b for i in range(3)])
        whole=integrate(1.)
        ref=np.array(list(map(float,vertex(mp.mpf(b)))))/b**2
        scale=lambda x:float(np.max(abs(x)/(1+abs(ref))))
        def small(a):return (2*c/b+D)*a**b/b-c*np.pi/np.sin(np.pi*b)*a**(2*b)/b
        u=.0001
        out.append(dict(b=b,whole=scale(whole-ref),small=scale(integrate(u)-small(u))))
    # b=0 comparison by explicit integration of the discarded tail
    for alpha,H in [(.013,.31),(.053,.12)]:
        d0=np.array([-1.5,-11/6,2/3])
        tail=np.array([quad(lambda y:(-2*c[i]*np.log(y)+d0[i]*(1-y))/y,alpha,1)[0] for i in range(3)])
        v=tail+c*np.pi**2/6+d0*(1-np.log(H))
        out.append(dict(alpha=alpha,H=H,tail_error=float(np.max(abs(v-bump(alpha,H))))))
    return out
def nested():
    # Independent positive-b quadrature, without performing x,z,r,u integrations algebraically.
    from scipy.special import roots_jacobi
    def rule(n,a,d):
        x,w=roots_jacobi(n,d-1,a-1)
        return (1+x)/2,w/2**(a+d-1)
    out=[]
    for b in (.5,.75):
        H=.34;c=np.array([1.,1.,0.]);D=np.array(list(map(float,parts(mp.mpf(b))[:3])))
        B=beta(1+b,1+b)
        def calc(n,transform=False,reg=False):
            x,w=rule(8,b,b);X=x*(1-x)
            K=np.array([1-1.5*X+b*X/2,1-2*X+X*X,X*(1-2*X/(1+b))])
            if reg:
                K-=c[:,None]*(1-2*(beta(b,1+b)-1/b)*X/B)
            C=c*int(not reg)
            P=K@w
            r,dr=rule(8,b,1)
            u,du=rule(n,b,1)
            if transform:
                u,du=rule(n,1,1)
                u=u**(1/b);du=du/b
            accum=0
            for t,h in zip(u,du):
                J=(2*C/b+D)*t**b/b-C*np.pi/np.sin(np.pi*b)*t**(2*b)/b
                L=C/b**2+D*H**(-b)/b-J
                # y=t*r in supported interval 0<physical ratio<H
                shape=(1+b)*(2+b)*r*(1-r)/B
                accum+=h*((1-H**b)*P*sum(dr)*t**b-H**b*L*(shape@dr)*(X@w))
            return accum*b**3
        ref=c*(1-H**b*(1+np.pi*b/(3*np.sin(np.pi*b))))-b*D/2
        out.append(dict(b=b,H=H,regular_error=float(max(abs(calc(12,True,True)+b*D/2))),transformed=float(max(abs(calc(12,True)-ref))),coarse=float(max(abs(calc(48)-ref))),fine=float(max(abs(calc(160)-ref)))))
    return out
def run():
    from multiprocessing import Pool
    zs=list(pts('v13wg'))
    with Pool(3) as pool:rows=pool.map(angle,zs)
    return dict(scope='Homogeneous extension of RR minus single lift in disjoint double collinear limits, unit radial upper bound. Still contains soft overlaps.',powers=list(range(-4,1)),variable='epsilon',colors=names,checks=check(),nested=nested(),points=dict(zip(zs,rows)))
if __name__=='__main__':
    (root/'results/v13integral.json').write_text(json.dumps(run(),indent=1)+'\n')
