"""Numerical checks using unexpanded angular and energy kernels."""
from v20mixsoft import *
from scipy.special import roots_legendre
from v20mixD import solve
import sympy as s
def direct(nu,A,B,C,x,y):
    # r = u/(u+v). Integrate the untouched angular mean first.
    a,b,c=[mp.mpf(p)*nu for p in [A,B,C]]
    R=a+b+c
    t=y/(x+y)
    def half(a,b,p,x,y):
        def f(s):
            u=p*s**(1/a);v=1-u
            return v**(b+c-1)*mp.hyp2f1(-c,-c,1,x*u/(y*v))
        return (p**a*y**c/a)*mp.quad(f,[0,1])
    return mp.exp(mp.euler*R)*mp.gamma(R)*(half(a,b,t,x,y)+half(b,a,1-t,y,x))
def double(nu,rule):
    a=2*nu
    C=mp.gamma(1-2*nu)/mp.gamma(1-nu)**2
    endpoint=((2*mp.beta(a,a)-4*mp.beta(a+1,a+1))*C
                    +mp.beta(a+2,a+2)*C*2*(1-2*nu)/(1-nu))
    out=endpoint*mp.beta(1+nu/2,2*nu)
    B=[mp.beta(a+i,a+i)for i in range(3)]
    for w,g in rule:
        h=1-w
        M,L,N=[B[i]*mp.hyp2f1(a+i,a+i,2*(a+i),h)for i in range(3)]
        F,G,K=[mp.hyp2f1(i-nu,i-nu,1,w)for i in range(3)]
        v=(M-(1+w)*L/2)*((1+w)*G-F)+w*h*h*N*K-2*w*L*G
        out+=w**(nu/2-1)*(v-w*endpoint*h**(2*nu-1))*g
    return 2*nu**2*out
def checks(n=36,k=14):
    t,d=roots_legendre(n)
    t=list(map(lambda x:mp.mpf(x+1)/2,t))
    rule=[(r,5*x**9*g/2)for x,g in zip(t,d)for r in [x**10/2,1-x**10/2]]
    L=[]
    for i in range(k//2+1):
        b=mp.mpf('.021')*mp.expjpi(mp.mpf(2*i)/k)
        L.append((b,double(b,rule),1 if i in [0,k//2]else 2))
    out=[mp.fsum(m*mp.re(v/b**j)for b,v,m in L)/k for j in range(5)]
    exact0=[mp.mpf(str(v.evalf(mp.dps))) for v in solve()['angular']]
    return dict(n=n,k=k,recovered=list(map(float,out)),difference=[float(a-b)for a,b in zip(out,exact0)])
def run():
    with mp.workdps(55):
        values=[]
        for z in [('.5','1','.5','2','5'),('.5','.5','1','6','1'),('.31','.47','.67','1','1.3')]:
            a,b,c,x,y=map(mp.mpf,z);nu=mp.mpf('.27')
            q=exact(nu,a,b,c,x,y);p=direct(nu,a,b,c,x,y)
            err=abs(q-p)/(1+abs(q))
            nu=mp.mpf('1e-6')
            s=jet(a,b,c,x,y)
            lim=abs(nu**2*exact(nu,a,b,c,x,y)-mp.polyval(s[::-1],nu))/nu**5
            assert err<1e-38 and lim<1000
            values.append(dict(args=z,err=float(err),scaled_jet=float(lim)))
        print('soft checks',values,flush=True)
        vc=[]
        for n in [22,32]:
            r=checks(n)
            print(r,flush=True)
            vc.append(r)
    return dict(angle=values,double=vc)
if __name__=='__main__':
    obj=run()
    (ROOT/'results/v20mix_check.json').write_text(json.dumps(obj,allow_nan=False,indent=1)+'\n',encoding='utf8')
