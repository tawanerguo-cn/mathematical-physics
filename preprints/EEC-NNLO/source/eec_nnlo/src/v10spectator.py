"""Exact direction average of A30 times open-angle EEC in the D40 group."""
import numpy as np,json
from v9factor import root
from math import pi,sqrt,acos,atan2,log
from scipy.integrate import quad
from v8b_group import W,A
def antenna(S,w):
    a=(1-S)*w;c=(1-S)*(1-w)
    return (S*S+c*c+2*a)/(S*c)
def moment(S):
    L=1-S
    return L*((-2*S/(1+S)+4*(S*S+1)/(L*L*(1+S)))*(-log(S))/L-1/L-2*(1+S)/L**2)
def caps(axis,legs,S,cut):
    # axis and original cluster rays in cluster rest frame
    n=np.array(axis,float);n/=np.linalg.norm(n)
    e=np.eye(3)[np.argmin(abs(n))]
    e=e-(e@n)*n;e/=np.linalg.norm(e)
    f=np.cross(n,e)
    rays=legs[:,:3]/legs[:,3,None]
    cs=1-cut*sqrt(S)/((1-S)*legs[:,3])
    given=list(zip(rays@n,rays@e,rays@f,cs))
    def fraction(w):
        if cut==0:return 1.
        z=1-2*w;q=2*sqrt(w*(1-w))
        intervals=[]
        for a,b,c,d in given:
            rho=q*sqrt(b*b+c*c)
            t=d-z*a
            if t>=rho:continue
            if t<=-rho:return 0.
            r=acos(t/rho);lo=(atan2(c,b)-r)%(2*pi);hi=lo+2*r
            intervals.append((lo,min(hi,2*pi)))
            if hi>2*pi:intervals.append((0,hi-2*pi))
        old=0.;s=0.
        for l,h in sorted(intervals):
            s+=max(0,l-old);old=max(h,old)
        return (s+2*pi-old)/(2*pi)
    return fraction
def density(S,z,window=lambda w:1.):
    if not 0<z<1 or not 0<S<1:raise ValueError('open angle and 0<S<1 required')
    L=1-S
    r=S*z/(1-L*z);m=S+L*r
    val=(antenna(S,r)*window(r)+antenna(S,1-r)*window(1-r))*L*m**3/(2*S)
    d=(1+S)**2-4*S/z
    if d==0:return float('inf')
    if d>0:
        r=(1-sqrt(d)/L)/2
        val+=(antenna(S,r)*window(r)+antenna(S,1-r)*window(1-r))*(S/z)**3/(2*S*L*sqrt(d))
    return val
def integral(S):
    t=4*S/(1+S)**2
    f=lambda z:density(S,z)*2*z*(1-z)
    return quad(f,0,t,epsabs=1.e-11)[0]+quad(lambda x:2*x*f(t+x*x),0,sqrt(1-t),epsabs=1e-10)[0]
def test():
    data=[]
    for S in (.11,.2704,.47,.67):
        L=1-S
        m=np.array([0,0,1,1])*sqrt(S)/2;n=m.copy();n[2]*=-1
        def raw(w):
            r=np.array([2*sqrt(w*(1-w)),0,1-2*w,1])*L/(2*sqrt(S))
            return A(m,n,r)*W([m,n,r])
        result=[S,moment(S),quad(raw,0,1)[0],integral(S)]
        assert np.ptp(result[1:])<2e-8,result
        data.append(result)
    # independent cap test with a nondegenerate four-ray configuration
    S=.2704;legs=np.array([[1,0,0,1],[-1,0,0,1],[0,1,0,1],[0,-1,0,1]])*sqrt(S)/4
    cut=.015;axis=np.array([.6,0,.8])
    cap=caps(axis,legs,S,cut)
    phi=np.arange(50000)*2*pi/50000
    rows=[]
    for w in [.08,.21,.29,.43,.51,.79]:
        V=(1-2*w)*axis[:,None]+2*sqrt(w*(1-w))*(np.array([.8,0,-.6])[:,None]*np.cos(phi)+np.array([0,1,0])[:,None]*np.sin(phi))
        ref=(((1-S)/sqrt(S)*(legs[:,3,None]-legs[:,:3]@V))>cut).all(axis=0).mean()
        rows.append([w,cap(w),float(ref)])
        assert abs(cap(w)-ref)<.0001
    return dict(moment=data,cap=rows)
def cone_integral(S,t,c):
    # Arb integral over a polar cap of cos(theta)>=c. Generic |t|<1.
    D=1-S;alpha=(1+S)/2;beta=D/2
    R=(S*(1-t*t)).sqrt()
    def inverse(k):
        f=lambda v:((beta*v+k*alpha*t)/R).asinh()
        return (f(1)-f(c))/D
    return -(1+2*(1+S)/D)*(1-c)/2+t*(1-c*c)/4-2*S*D/(S+1)*inverse(-1)+4*(1+S*S)/(D*(1+S))*inverse(1)
def witness_caps():
    from v10a_split import event,witness,double,R,ctx
    from itertools import combinations
    with ctx.workdps(70):
        w=[3,4,0]
        i,j,k,l,r=event(w)
        planes=[(i,j,k,l),(i,l,k,j),(i,j,l,k),(i,l,j,k)]
        S=(R(13)/25)**2
        legs=planes[0]
        W=witness(w)
        coeffs=list(map(R,W['weights']))
        axes=[double(*q)[0] for q in planes]
        def cosinus(p,q):return sum(x*y for x,y in zip(p[:3],q[:3]))/(p[3]*q[3])
        out={}
        for j in (5,7,10,13,16):
            q=[1/(10**j*4*p[3]*r[3]) for p in legs]
            assert all((1-cosinus(legs[a],legs[b]))>2*(q[a].sqrt()+q[b].sqrt())**2 for a,b in combinations(range(4),2))
            rem=sum(v*cone_integral(S,cosinus(m,p),1-2*d) for m,v in zip(axes,coeffs) for p,d in zip(legs,q))/16
            if j==10:assert R(W['remaining_arb']).contains(rem)
            assert rem>0
            out[j]=str(rem)
        return out
def full(S,z,h):
    # Normalized rest-frame direction in D=2+2h, summed unordered pairs.
    from scipy.special import beta
    L=1-S
    def terms(r):
        a=L*r;c=L*(1-r)
        return (r*(1-r))**(h-1)*(h*(S/c+c/S)+2*a/(S*c)+2*(h-1))
    r=S*z/(1-L*z)
    val=(terms(r)+terms(1-r))*L*(S+L*r)**3/(2*S)
    d=(1+S)**2-4*S/z
    if d>0:
        r=2*S*(1-z)/(z*L*(L+sqrt(d)))
        val+=(terms(r)+terms(1-r))*(S/z)**3/(2*S*L*sqrt(d))
    return val/beta(h,h)
def test_dimension():
    from scipy.special import beta,hyp2f1
    from v9dipole import projection,mp,cdr
    rows=[]
    for h in (1.125,1.625,2.5):
        for S in (.11,.2704,.67):
            L=1-S
            B=hyp2f1(1,h,2*h,L)
            val=(-2*S*L/(S+1)+4*(1+S*S)/(L*(1+S)))*B-1-2*(1+S)/L+(h-1)*(2*(1+S)/L*(1-S*B)-1)
            def raw(w):
                a=L*w;c=L*(1-w)
                return 2*w*(h*(S*S+c*c)+2*a+2*(h-1)*S*c)/((a+S)*(c+S))
            ref=quad(raw,0,1,weight='alg',wvar=(h-1,h-1),epsabs=1e-13,epsrel=1e-12)[0]/beta(h,h)
            assert abs(val-ref)<1.e-11
            rows.append(['W',h,S,val,ref])
        for z in (.1,.5,.9):
            s0=z/(1+sqrt(1-z))**2
            for j in (0,1):
                def f(S):
                    return full(S,z,h)*S**((h-1)*(1+j))*(1-S)**(2*h-1)
                # cancel the square root, keep the threshold away from the endpoints
                val=quad(lambda t:2*t*s0*f(s0*(1-t*t)),0,1,epsabs=2e-10,epsrel=3e-10)[0]
                val+=quad(f,s0,1,epsabs=2e-10,epsrel=3e-10)[0]
                with mp.workdps(32):
                    ref=float(projection(mp.mpf(str(z)),1-h)((0,j,0))/cdr(1-h))
                assert abs(val-ref)<3e-8*(1+abs(ref)),(z,h,j,val,ref)
                rows.append(['z'+str(j),h,z,val,ref])
    return rows

if __name__=='__main__':
    doc=test()
    doc['dimension']=test_dimension()
    doc['cap_residue']=witness_caps()
    print(doc['cap_residue'])
    (root/'results/v10spectator.json').write_text(json.dumps(doc,indent=1)+'\n')
