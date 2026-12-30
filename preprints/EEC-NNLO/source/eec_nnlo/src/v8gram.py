"""Flatten simultaneous collinear/Gram boundaries. Independent moment and Jacobian checks."""
from mpmath import mp
from v7energy import root,json
import sympy as sp
def chart(T,h,R,x,b,g,w):
    Q=R+T*(1+h-2*R)+2*b*mp.sqrt(T*(R-h)*(1-R)*(1-T))
    A=R*Q/T;t=A-h;z=h/A
    y=x+(1-2*x)*z+2*g*mp.sqrt(x*(1-x)*z*(1-z))
    r=[R*x,R*(1-x),1-R];q=[Q*y,Q*(1-y),1-Q]
    d=[p*l/T for p,l in zip(r,q)]
    a=t+d[0]-d[1];u=1/T-1-t-d[2]
    D1=4*t*d[0]-a*a;D2=4*t*d[2]-u*u
    s13=(r[0]*q[2]+q[0]*r[2])/T+(-a*u+w*mp.sqrt(D1*D2))/(2*t)
    return [*r[:2],*q[:2],t,D1,D2,s13]
def verify():
    R,Q,h,T,x,y,f=sp.symbols('R Q h T x y f')
    D2=4*(R*Q-h*T)*(1-R)*(1-Q)-(R+Q-2*R*Q-T+h*T)**2
    D1=4*(1-f)*x*y-(x+y-f)**2
    assert sp.expand(D2+(Q-R-T*(1+h-2*R))**2-4*T*(R-h)*(1-R)*(1-T))==0
    assert sp.expand(D1+(y-x-(1-2*x)*f)**2-4*x*(1-x)*f*(1-f))==0
    mp.dps=125
    v=mp.mpf;T=v('.41')
    cases=[]
    for args in [('.3','.5','.26','.3','-.4'),('1e-12','.55','2e-6','-.999999999999','.9'),('1e-9','.63','.6','.999999999','-.999999')]:
        h,R,x,b,g=map(v,args);z=chart(T,h,R,x,b,g,1)
        assert min(z)>0 and z[-1]<1-h
        J=abs(mp.det(mp.jacobian(lambda *a:chart(T,*a,1)[:5],[h,R,x,b,g])))
        p=J*T**(-2)*mp.sqrt((1-b*b)*(1-g*g)/(z[5]*z[6]))
        print(mp.nstr(p-1,6));assert abs(p-1)<v('1e-37')
        cases.append([args,mp.nstr(p-1,6)])
    eps=v('-.47');B=mp.beta(1-eps,1-eps)
    moments=[mp.quad(lambda x: (x*(1-x))**(-eps)*f(x*(1-x)),[0,.5,1])/B for f in
       (lambda z:2/z-3-eps,lambda z:2/z-4+2*z,lambda z:2-4*z/(1-eps))]
    exact=[-4/eps+5-eps,-4/eps+4+(1-eps)/(3-2*eps),2-2/(3-2*eps)]
    for a,b in zip(moments,exact):assert abs(a-b)<v('1e-28')
    return dict(jacobian=cases,averages=list(map(lambda a:mp.nstr(a,35),moments)))
if __name__=='__main__':
    print(verify())
