from v15gauss import *
from scipy.special import roots_jacobi,beta,hyp2f1
def direct(z,H,n):
    # No Schwinger parameters. K -> p5 + (34). Average in rest frame of 34.
    def rule(a,b):
        t,w=roots_jacobi(n,b-1,a-1)
        return (t+1)/2,w*2**(1-a-b)
    t,G=rule(2*H+1,4*H+1)
    v,F=rule(2*H+1,2*H)
    w,L=rule(2*H,H)
    x,P=rule(H,H)
    v=v[:,None,None];w=w[None,:,None];x=x[None,None,:]
    weight=F[:,None,None]*L[None,:,None]*P[None,None,:]
    tot=0.;Q=(2*H-1)/(H-1)
    for u,W in zip(t,G):
        a=1-z*u;y=(1-u)*v/a;g=z*u*y;M=(1-u)*(1-v)
        A=u-g;B=y-g;Z=g*M/(A*B)
        R=x+Z-2*x*Z
        m=(1-((x-Z)/R)**2).clip(0,1)
        C=hyp2f1(1,.5,H,m)/R
        s15=w*A*x;D=A-s15;s34=M*(1-w)
        K=(s15+w*M)*(1+s34*Q/D)-(D+s34)*w*M/D*(1+(Q-2)*s15*s34/(D*w*M))
        tot+=W/a**(2*H+1)*np.sum(weight*C*K/((D+s34)**2*w*B))
    return tot*(z*(1-z))**(H-1)/(2*beta(H,H)**2)
@lru_cache(None)
def compact():
    return [(tuple(map(int,i.split(','))),S.lambdify(h,S.sympify(v),'mpmath')) for i,v in json.loads((root/'results/v15gauss_coeff.json').read_text()).items()]
def fast(z,b):
    base=mp.beta(b-2,b)*mp.beta(2*b-4,b-2)*mp.beta(2,2*b-1)*mp.beta(2,3*b-3)*mp.beta(2,2*b)
    return pref(z,b)*base*mp.fsum(v(b)*angular(z,b,*i) for i,v in compact())
def operator():
    # Direct determinant differentiation, compared before any quadrature.
    def run(xx,yy,ee,kk,ll,W,b):
        u=W*yy;v=u*xx
        c=mp.matrix([v,u-v,W-u])
        U=kk/(1-kk);T=ee*(1+U)/(1-ee);V=ll/(1-ll)
        D=1+W
        def f(a3,a4,a5,d5,l34,l35,l45):
            L=mp.matrix([[0,l34+U*D/u,l35],[l34+U*D/u,0,l45],[l35,l45,0]])
            P=mp.eye(3)+mp.diag(list(L*c))-L*mp.diag(list(c))
            a=mp.matrix([a3+T*D/v+U*D/u,a4+U*D/u,a5])
            d=mp.matrix([1,1,d5+V*D/c[2]])
            C=1+mp.fdot(d,mp.diag(list(c))*mp.lu_solve(P,a))
            return mp.det(P)**(-b)*C**(-2*b-1)
        p=(mp.one,)*7
        def derive(*ids):return mp.diff(f,p,tuple(ids.count(i) for i in range(7)),addprec=15)
        z=sum(derive(0,3,i,j) for i in (0,4) for j in (2,6))-derive(0,3,1,5)
        return abs(z/f(*p)/(1-ll)-srcpoint(xx,yy,ee,kk,ll,W,b))
    return [float(run(*map(mp.mpf,row)))for row in [('.3','.5','.2','.4','.5','1.4','2.4'),('.7','.6','.4','.1','.1','.6','1.1')]]
if __name__=='__main__':
    mp.dps=36
    print(operator(),flush=True)
    for z in [.15,.5,.82]:
        a=row(mp.mpf(str(z)),mp.mpf(3));print(z,a,[direct(z,3,n)/float(a)-1 for n in (12,24,40)],flush=True)
