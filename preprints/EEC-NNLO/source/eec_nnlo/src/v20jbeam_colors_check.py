"""Interior checks by direct quadratures of the moving s pole and the Gauss kernel."""
if __name__=='__main__':
    import os
    os.environ['V20JBEAM_PRECISION']='17'
from v20jbeam_move import *
import numpy as np
from scipy.special import hyp2f1,beta,roots_jacobi
from scipy.integrate import quad_vec,quad

def moving_check(B,t,Y):
    def val(x):return sum(float(c)*B**j for j,c in enumerate(x.coeffs()))
    def direct(t,Y):
        g=(t-Y)/(1-Y)
        def S(w):
            def sg(q):return B*(1-w)/(1+7*B)/(1-q)*hyp2f1(1,1+6*B,2+7*B,(1-w)/(1-q))
            return (1-w)**(7*B)*np.array((1.,sg(0),sg(g)))
        def fun(w):
            a,c,d=S(w)
            return (B*w**B)*np.array((a/w,c/w,d/w,a/(w-g),d/(w-g)))
        w=quad_vec(fun,t,1,epsabs=2.e-14,epsrel=2.e-13)[0]/t**B
        a,c,d=S(t)
        return np.array([a,c,*w[:2],d,*w[2:]])/(1-t)**(7*B)
    U=direct(t,Y)
    L=[np.array(m,dtype=float)for m in moving()]
    I=np.eye(8)
    tgrad=B*(L[0]/t-L[1]/(1-t)-(L[2]-2*I)/(Y-t))@U
    ygrad=B*((L[2]-2*I)/(Y-t)+(L[3]+2*I)/Y-L[4]/(1-Y))@U
    def deriv(f,a,h=1.e-4):
        return (f(a-2*h)-8*f(a-h)+8*f(a+h)-f(a+2*h))/(12*h)
    dt=np.max(abs(tgrad-deriv(lambda t:direct(t,Y),t)))
    dy=np.max(abs(ygrad-deriv(lambda Y:direct(t,Y),Y)))
    g=(t-Y)/(1-Y)
    def sample(arg):
        n,j,l,wp,tp,lp,yp=arg
        v,z=roots_jacobi(48,6*B+l,B+j-1)
        z/=sum(z);u=(1+v)/2
        def f(w):
            s=w+(1-w)*u
            return (1-w)**(7*B+l+j)*w**(B+wp)*np.dot(z,s**n/(s-g))
        a=quad(f,t,1,epsabs=2.e-14,epsrel=2.e-13)[0]*B*beta(B+j,1+6*B+l)/beta(B,1+6*B)
        a*=t**(tp-B)*(1-t)**(lp+1-7*B)*(Y-t)**yp/(1-Y)
        b=sum(val(v)*U[i]*t**x*(1-t)**y*(Y-t)**z*(1-Y)**r for (i,x,y,z,r),v in wfull(arg).items())
        return abs(a-b)
    args=[(-1,1,4,0,-1,-6,2),(-1,2,4,-1,0,-7,1),(0,0,5,-1,0,-6,2),
          (0,1,3,0,-1,-5,1),(1,0,4,-1,0,-5,2),(2,0,3,-1,0,-4,2)]
    return dict(b=B,t=t,Y=Y,dt_abs=float(dt),dy_abs=float(dy),ws_abs=float(max(map(sample,args))))

def gauss_check(B,Y):
    def val(x):return sum(float(c)*B**j for j,c in enumerate(x.coeffs()))
    errs=[]
    for A,D in [(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(4,1),(4,2),(5,0),(5,1),(6,0)]:
        for code,z in enumerate((0,Y,1-Y)):
            a=beta(A+6*B,D+B)/beta(1+6*B,B)*hyp2f1(1,A+6*B,A+D+7*B,z)
            kernel=(1-z)**B*hyp2f1(7*B,B,1+7*B,z)
            c=sum(val(v)*kernel**i*Y**x*(1-Y)**y for i,x,y,v in kernel2(A,D,code))
            errs.append(abs(a-c))
    return dict(b=B,Y=Y,max_abs=float(max(errs)),count=len(errs))

if __name__=='__main__':
    pts=[(.011,.187,.46),(.007,.37,.615),(.013,.286,.54)]
    out=dict(precision=ctx.cap,moving=[moving_check(*p)for p in pts],gauss=[gauss_check(b,y)for b,t,y in pts])
    print(out,flush=True)
    assert max(v[k]for v in out['moving']for k in ('dt_abs','dy_abs','ws_abs'))<1.e-10
    assert max(v['max_abs']for v in out['gauss'])<1.e-9
    (results/'v20jbeam_colors_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
