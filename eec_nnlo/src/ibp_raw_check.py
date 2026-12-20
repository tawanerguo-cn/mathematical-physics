"""Direct finite-epsilon evaluation of the one-loop interference and Catani operator.
Independent arithmetic path using Feynman-parameter boxes, without Li_n expressions.
"""
import mpmath as mp
import json
from ibp_vv import hard, pole_density, OUT
from ibp_raw import density

def one_loop(y,z,w,e):
    P=mp.pi**2
    norm=mp.exp(mp.euler*e)*mp.gamma(1+e)*mp.cos(mp.pi*e)
    gamma=norm*mp.beta(1-e,1-e)*(1-2*e)
    def bub(x):
        return gamma*x**(-e)/(e*(1-2*e))
    def box(y,z):
        def k(t):
            a=y*t
            b=z+(1-z)*t
            return (a**(-e)-b**(-e))/(e*(b-a))
        return -gamma*mp.quad(k,[0,mp.mpf('.25'),1])
    a,b,c,d=bub(mp.mpf(1)),bub(y),bub(z),bub(w)
    X=box(y,z)
    def raw(y,z,b,c):
        Y=box(w,z)
        # hep-ph/0112081v1 Eqs 4.13 and 4.14, direct unexpanded.
        A=((-3+e+2*e**2)*a+(-4/e+12-8*e)*b)/(y*z)
        A+=y/z*((-2/e+8-10*e+3*e**2+e**3)*c+(-3+4*e+e**2-2*e**3)*a+(-2/e+8-10*e+4*e**2)*b)
        A+=((4/e-12+9*e-e**2)*c+(6-2*e-4*e**2)*a+(4/e-12+8*e)*b)/z
        A+=y*(1-e)*(c-a)/(1-z)**2
        A+=y*((3-5*e+2*e**3)*c+(-3+4*e+e**2-2*e**3)*a)/(1-z)
        A+=(4-3*e-3*e**2-2*e**3)*(a-c)/(1-z)+(4-9*e+6*e**2-e**3)*c
        A+=X*(8*(-1+e)/z+y**2/z*(-2+4*e-2*e**2)+y/z*(6-8*e+2*e**2)
              +z*(-2+2*e-8*e**2)+(4-3*e+3*e**2)+2*(1-e)/(y*z))
        B=((3-e-2*e**2)*a+(2/e-6+4*e)*d)/(y*z)
        B+=y/z*(-e**2*(1-e)*c+(3-4*e-e**2+2*e**3)*a+(2/e-8+10*e-4*e**2)*d)
        B+=(e*(1-e)*c+(-6+2*e+4*e**2)*a+(-4/e+12-8*e)*d)/z
        B+=2*(d-a)/(y+z)**2+2*e*(a-2*d)/(y+z)
        B+=y*(1-e)*(a-c)/(1-z)**2
        B+=y*((3-4*e-e**2+2*e**3)*a+(-3+5*e-2*e**3)*c)/(1-z)
        B+=(2+e-5*e**2-2*e**3)*(c-a)/(1-z)+(2-7*e+2*e**2+3*e**3)*c+(-4+10*e-4*e**2)*d
        B+=Y*(8-4*e-(1-y)/z*4*(1-e)+(y+z)*(-4+4*e-6*e**2-2*e**3)+y**2/z*(-2+4*e-2*e**2))
        return A,B
    v=raw(y,z,b,c)
    t=raw(z,y,c,b)
    return tuple((x+u)/(2*(1-e)) for x,u in zip(v,t))

def unexpanded(y,z,w,e,pol):
    A,B=one_loop(y,z,w,e)
    res=[]
    def norm(e):
        return mp.exp(mp.euler*e)/mp.gamma(1-e)
    M=norm(e)*(y*z*w)**(-e)
    tree=(1-e)*(y/z+z/y)+2*w/(y*z)-2*e
    for C,f in ((0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1)):
        C,f=mp.mpf(C),mp.mpf(f)
        F=mp.mpf(1)
        col=[1,C,C*C,f,C*f,f*f]
        b=(11*C-4*f)/6
        p=mp.pi**2
        u=mp.zeta(3)
        K=(mp.mpf(67)/18-p/6)*C-10*f/9
        Hq=F*C*(13*u/2+mp.mpf(245)/216-23*p/48)+F**2*(-6*u-mp.mpf(3)/8+p/2)+F*f*(p/12-mp.mpf(25)/54)
        Hg=C*C*(u/2+mp.mpf(5)/12+11*p/144)-C*f*(mp.mpf(116)/54+p/36)+F*f+20*f*f/27
        V=C*A+(C-2*F)*B-b*tree/e
        def I(e):
            return -norm(e)*mp.cos(mp.pi*e)*((C/e**2+(3*C/4+b/2)/e)*(y**(-e)+z**(-e))
                       +(2*F-C)*(1/e**2+3/(2*e))*w**(-e))
        X=-b/e*I(e)+mp.exp(-mp.euler*e)*mp.gamma(1-2*e)/mp.gamma(1-e)*(b/e+K)*I(2*e)+norm(e)*(2*Hq+Hg)/(2*e)
        exact=M*(I(e)*V+(X-I(e)**2/2)*tree)
        pole=sum(sum(a*b for a,b in zip(col,pol[6*i:6*i+6]))*e**(i-4) for i in range(4))
        res.append(exact-pole)
    a,b,c,d,h,k=res
    b,c=(b-c)/2,(b+c)/2-a
    d,h=(d-h)/2,(d+h)/2-a
    return (a,b,c,d,k-a-b-c-d-h,h)

def main():
    mp.mp.dps=76
    cases={}
    for v in (('.2','.35','.45'),('.16','.78','.06')):
        y,z,w=map(mp.mpf,v)
        pol=pole_density(y,z,w)
        val=density(y,z,w)
        e=mp.mpf('1e-12')
        avg=[(a+b)/2 for a,b in zip(unexpanded(y,z,w,e,pol),unexpanded(y,z,w,-e,pol))]
        err=max(abs(a-b) for a,b in zip(val,avg))
        print(v,mp.nstr(err,8),flush=True)
        assert err<mp.mpf('1e-15')
        cases[','.join(v)]=dict(operator=val,symmetric=avg,max_abs_dev=err)
    (OUT/'ibp_raw_check.json').write_text(json.dumps({'dps':mp.mp.dps,'eps':'1e-12','points':cases},default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
