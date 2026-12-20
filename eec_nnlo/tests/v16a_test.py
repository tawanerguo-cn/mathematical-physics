"""Direct circular integration and inverse DAK ten-edge radial test."""
from v16a import cap,np,pi,sqrt,log,json,ROOT
from scipy.integrate import quad
from scipy.optimize import brentq
from itertools import combinations
def check_cap():
    worst=0
    for r in [.003,.34,.81,.99]:
        for c in [(.5*(1-r))**2,(1-r)**2,.8,1.,2.,5.]:
            def integrand(phi,k):
                x=(1-r)**2+4*r*np.sin(phi/2)**2
                return np.log(min(1.,x/c))*((1-r*r)/x)**k
            b=np.arccos(np.clip((1+r*r-c)/(2*r),-1,1))
            I,J=[quad(integrand,0,pi,args=(k,),epsabs=1e-12,epsrel=1e-13,points=[b],limit=200)[0]/pi for k in (0,1)]
            L,M=cap(r,c)
            worst=max(worst,abs(I-L-M),abs(J-L+M))
    assert worst<2e-12
    return worst
def check_ray():
    H=.4;S=H/9;Q=sqrt(S)
    I=Q/2*np.array([1,0.,0.,1])
    K=Q/2*np.array([1,0.,0.,-1])
    G=4*Q*np.array([1,1.,0.,0.])
    L=(1-H)/(10*Q)*np.array([1,0.,1.,0.])
    m=5*Q/2*np.array([1,.8,0,.6])
    n=5*Q/2*np.array([1,.8,0,-.6])
    assert np.allclose(I+G+K,m+n)
    def s(x,y):return 2*(x[0]*y[0]-x[1:]@y[1:])
    def direction(x,t,phi):
        u=x*t;v=x*(1-t);r=sqrt(1+4*t*(1-t)*u*v/(1-x))
        a=(1+r-2*(1-t)*v)/(2*(1-v));c=(1-r-2*(1-t)*u)/(2*(1-u))
        h=a*t+c*(1-t)
        r=2*sqrt(h*(1-h))
        J=Q/2*np.array([1,r*np.cos(phi),r*np.sin(phi),1-2*h])
        i=(I-c*(I+K)-(1-t-c)*x*J)/(a-c);k=I+K-i-x*J
        assert abs(s(i,i))+abs(s(k,k))<1e-12
        assert abs(s(i,J)-S*t)+abs(s(k,J)-S*(1-t))<1e-12
        edges=[s(p,J) for p in (i,k,G,L)]
        def E(a,b):return S*s(a,b)/(s(a,J)*s(b,J))
        return min(x*min(edges),min(s(a,b) for a,b in combinations((i,k,G,L),2))),edges,E(m,n)-E(I,K)-E(m,L)-E(n,L)+E(I,L)+E(K,L)
    err=0
    for j,(t,phi) in enumerate([(.1,.7),(.85,.7),(.46,.17),(.55,1.68)]):
        # Compare the entire dilogarithmic kernel with direct reflected
        # eikonals, including both sides of p=Z.
        J=Q/2*np.array([1,2*sqrt(t*(1-t))*np.cos(phi),2*sqrt(t*(1-t))*np.sin(phi),1-2*t])
        M=s(m,J)/H;N=s(n,J)/H
        Z=M/(M+N)
        A=min(S*t,S*(1-t),s(G,J))
        et=(J-N*m-M*n)/sqrt(H*M*N)
        for p in [.65*Z,1-.65*(1-Z),.48]:
            aa=Z*(1-p);bb=p*(1-Z)
            c=A/((1-H)*(M+N)*max(aa,bb));u=sqrt(min(aa,bb)/max(aa,bb))
            U,V=cap(u,c)
            if p>Z:U,V=V,U
            if p>Z:V+=log(A)
            else:U+=log(A)
            val=2*(4/9)*np.cos(phi)/sqrt(t*(1-t))/(M+N)*(.5*U/Z+.5*V/(1-Z))
            def el(psi):
                LL=(1-H)*(((1-p)*m+p*n)/H+sqrt(p*(1-p)/H)*et*np.cos(psi))
                def E(a,b):return S*s(a,b)/(s(a,J)*s(b,J))
                return (E(m,n)-E(I,K)-E(m,LL)-E(n,LL)+E(I,LL)+E(K,LL))*log(min(A,s(J,LL)))
            q=np.arccos(np.clip((1+u*u-c)/(2*u),-1,1))
            ref=quad(el,0,pi,points=[q],epsabs=1e-11,epsrel=1e-11)[0]/pi
            assert abs(val-ref)/(1+abs(ref))<2e-10,(val,ref)
        _,r,b=direction(0,t,phi)
        assert np.argmin(r)==j
        eta=1e-10
        end=brentq(lambda x:direction(x,t,phi)[0]-eta,eta,.03,xtol=1e-22)
        val=-quad(lambda v:direction(np.exp(v),t,phi)[2],log(eta),log(end))[0]
        err=max(err,abs(val-b*log(min(r)))/(1+abs(val)))
    assert err<3e-6
    return err
def check():
    print('Cap and inverse DAK',check_cap(),check_ray())
    def fetch(n):return json.loads((ROOT/('results/'+n+'.json')).read_text())
    a=fetch('v16a')
    assert abs((a['mean'][-1][0]-fetch('v15a')['high']['Cpar_su3'])/a['se'][-1][0])<3
    for name in ['v16a_pair','v16a_raw']:
        ref=fetch(name)
        d=(np.array(a['mean'])[-3:,-1]-ref['mean'])/np.hypot(np.array(a['se'])[-3:,-1],ref['se'])
        print(name,d)
        assert max(abs(d))<4
if __name__=='__main__':check()
