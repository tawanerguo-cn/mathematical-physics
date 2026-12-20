"""Physical f^rho and local cancellation of the folded collinear limit."""
from v5rq_quad import *
import mpmath as mp
from scipy.special import roots_legendre
from itertools import permutations
def angle(z,n):
    t,w=roots_legendre(n)
    t=(t+1)/2
    w=w*15*t*t*(1-t)**2
    t=t**3*(1+3*(1-t)+6*(1-t)**2)
    d=1-z*t;v=1-t
    s,u=z*t*v/d,(1-z)*t/d
    ans=0
    for a,b,c in [(s,u,v),(u,s,v),(u,v,s)]:
        ans+=np.dot(w*t**2*v**2/(2*d**3),(b*b+c*c+2*a)/(b*c)*np.log(b/c)**2)
    return ans*11/144
def formula(z):
    z=mp.mpf(str(z))
    def L(a,b,c):
        B=3+a+b;C=3+a+c
        return z**a*(1-z)**b*mp.beta(B,C)*mp.hyp2f1(B,B,B+C,z)/2
    def G(h):
        t=0
        for p in [(0,1,2),(1,0,2),(1,2,0)]:
            for a,b,c,f in [(0,1,-1,1),(0,-1,1,1),(1,-1,-1,2)]:
                ex=[a,b+h,c-h]
                t+=f*L(*(ex[i] for i in p))
        return t
    return 11*mp.diff(G,0,2)/144
def shift(n):
    a,w=roots_legendre(n)
    x=(1+a)/2;w=w*3*x*(1-x);x=x*x*(3-2*x)
    U=x[:,None];C=(1-U)*x;A=(1-U)*(1-x)
    T=(U**2+C**2+2*A)/(U*C);m=2*A*C*U/((A+U)*(A+C)*(U+C))
    s=11/144*(1-U)*np.log(C/U)**2*T
    return np.array([w@(s*m)@w]+[w@(s*sum(r*((h*k-r)/(h*k))*(2*r/(h*k)-1)**j for r,h,k in ((A,A+U,A+C),(U,A+U,C+U),(C,A+C,U+C))))@w for j in (1,2)])
def rays():
    funs=[ct.CDLL(str(work/path)).samplequad for path in ['old128.so','rq128.so']]
    peak=qmc.Sobol(5,seed=166019).random_base2(15)[7092]
    other=np.random.default_rng(6365).uniform(.14,.86,(24,5))
    data=[]
    for k in [2,3,4,5,6,7,8,9,10]:
        x=np.vstack((peak,other));x[:,3]=1-10.**-k
        t0=x.copy()
        v=(x**2*(3-2*x))
        U,u,t,r,phi=v.T;A=(1-U)*u;C=(1-U)*(1-u)
        Born=(U**2+C**2+2*A)/(U*C)
        m=2*A*U*C/((A+U)*(A+C)*(U+C))
        target=(1-U)*np.prod(6*x[:,:3]*(1-x[:,:3]),axis=1)*m*Born*(t*t+(1-t)**2)*(np.log(t*(1-t))+1/3)*np.log(C/U)/4
        y=np.zeros((2,len(x),24))
        for l,fun in enumerate(funs):fun(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y[l].ctypes.data),2)
        res=y[:,:,21]*(1-t0[:,3])
        data.append(dict(k=k,target=target[0],raw=res[0,0],corrected=res[1,0],worst_raw_minus_target=float(max(abs(res[0]-target))),worst_corrected=float(max(abs(res[1])))))
    return data
def run():
    mp.mp.dps=36
    g=11*(7*mp.pi**4/15-11*mp.pi**2/4-mp.mpf(99)/8)/108
    out=dict(weight='2z(1-z) times (2z-1)^j',exact=str(g),shift={n:shift(n).tolist() for n in (64,160,400,1024)},angles=[],rays=rays())
    for x in z:
        y=formula(x)
        out['angles'].append(dict(z=x,analytic=str(y),quad=angle(x,180)))
    print(out['rays'][-1],out['shift'][1024],out['angles'][4])
    assert abs(float(g)-shift(400)[0])<2.e-7
    assert max(abs(i['quad']/float(i['analytic'])-1) for i in out['angles'])<2e-9
    assert out['rays'][-1]['worst_raw_minus_target']<1.e-6 and out['rays'][-1]['worst_corrected']<1e-6
    (R/'v5skew.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
