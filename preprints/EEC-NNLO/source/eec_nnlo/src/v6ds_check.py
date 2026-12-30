"""Full repaired four-order REAL*16 tests, and direct angular quadrature."""
import json
from itertools import combinations
from fractions import Fraction as Q
from mpmath import mp
from v6ds import linear
from v5ds import ROOT
import v5ad_limits as ref
import v5ad4
import v5ds_jet as jet
import numpy as np
from numpy.polynomial.legendre import leggauss
def project(n):
    z,w=leggauss(n)
    z,w=(z+1)/2,w/2
    cs=np.cos(np.pi*z)
    tot=0
    for t,h in zip(np.pi*z/2,np.pi*w/2):
        x=np.sin(t)**2
        y=np.cos(t)**2
        l=np.sin(t)*np.cos(t)
        a,b=sorted((np.pi/2-t,t))
        for lo,hi in ((0,a),(a,b),(b,np.pi/2)):
            R=np.tan((lo+(hi-lo)*z))[:,None]
            D=1+R**2
            delta=2*x-1-2*l*R*cs
            B=2*(1-(delta/np.sqrt(D))**2)/D
            kp=np.sqrt((x*R-l)**2+2*x*R*l*(1+cs))
            km=np.sqrt((y*R-l)**2+2*y*R*l*(1-cs))
            v=(B*(kp+km)*R-2*(x*x+y*y))*D
            tot+=(4*l*h*(hi-lo))*(w@v@w)
    return float(tot)

def mdot(k,p):
    return 2*(k[3]*p[3]-mp.fdot(k[:3],p[:3]))

def mass(k):
    return mp.sqrt(mdot(k,k)/2)

def boost(P):
    T=sum(P)
    E=T[3]
    h=T[:3]
    m=mass(T)
    return [((p[:3]+h*((mp.fdot(p[:3],h)/(m+E)-p[3])/m))/m,
             (p[3]*E-mp.fdot(p[:3],h))/m**2) for p in P]

def dak(a,b,c):
    u=mdot(a,b)
    v=mdot(b,c)
    w=mdot(a,c)
    y=v/(u+v)
    rho=mp.sqrt(1+4*y*(1-y)*u*v/((u+v+w)*w))
    x=(1+rho+v*(1+rho-2*y)/(u+w))/2
    z=(1-rho+u*(1-rho-2*y)/(v+w))/2
    g=x*a+y*b+z*c
    return g,a+b+c-g

def near_axis(lam,theta):
    i=mp.matrix([1,0,0,1])/4
    j=mp.matrix([0,1,0,1])/3
    g=mp.matrix([-3,-4,0,5])/12
    n=mp.matrix([2,-1,2])/3
    def split(y,z):
        R=mp.matrix([mp.sqrt(1-y*y-z*z),y,z,1])/2+g
        m=mass(R)
        t=mp.fdot(n,R[:3])
        k=mp.matrix([*(m*n+R[:3]*(t/(m+R[3]))),t])
        return lam*(R+k)/2,lam*(R-k)/2
    def err(y,z):
        p,q=split(y,z)
        _,s=dak(g,q,p)
        return s[1]/s[3]-theta*3/5,s[2]/s[3]-theta*4/5
    y,z=mp.findroot(err,(0,0))
    p,q=split(y,z)
    P=[i,j,p,q,g]
    P=[v/mass(sum(P)) for v in P]
    return P

def angular_term(P):
    i,j,p,k,g0=P
    u=mdot(p,k)
    Z=mdot(p,g0)
    z=mdot(k,g0)
    G=(Z**2+z**2)/(u*(Z+z+u)**2)
    val=0
    for a,b in ((p,k),(k,p)):
        g,s=dak(g0,a,b)
        d,q,e,t,c,h=[mdot(r,v) for r,v in combinations((i,j,s,g),2)]
        # combinations gives ij,is,ig,js,jg,sg.
        A=d+t
        B=e+h
        r=h/B
        xi=t-r*A
        W=jet.M((d,q,e,t,c,h),4)
        val-=G*linear(A,B,c,r)*xi*W/(16*q*h)
    return val

def approxb(t):
    p1=(Q(1),Q(0),Q(0),Q(1))
    p5=(2*(1-t*t)/(1+t*t),4*t/(1+t*t),Q(0),Q(2))
    p2=(-Q(3),Q(0),Q(0),Q(3))
    return (p1,p2,*jet.hard_soft()[2:4],p5)
def ray(t):
    a=jet.inv(approxb(t))
    return tuple(v/sum(a[i] for i in (0,3,6)) for v in a)

def target():
    a,x,X,b,y,Y,c,u,z,Z=ray(Q(0))
    h=z+Z
    m=y+Y-c*u/h
    G=(z*z+Z*Z)/(u*h*h)
    B=2*(c*u*(y+Y)*h-(y*Z-Y*z)**2)/(u*u*(y+Y)**2*h*h)
    S=2*c/(m*h)
    W5=2*((x+z)*y/(x+y+z)+(X+Z)*Y/(X+Y+Z))
    W4=2*(x+X+h)*m/(x+X+h+m)
    T=(c*c+2*a)/c
    return T*(B*W5-G*S*W4)/8

def scaled(prog,tests):
    Y=ref.evaluate(prog,[p for p,_,_,_ in tests],mode=2)
    return [b*lam**3*(rr-s-d) for (p,b,lam,extra),(rr,s,d) in zip(tests,Y)]

def cut(n,v=.03):
    z,w=leggauss(n)
    z,w=(z+1)/2,w/2
    cs=np.cos(np.pi*z)
    tot=0
    Rmax=np.sqrt(1/v-1)
    for t,h in zip(np.pi*z/2,np.pi*w/2):
        x=np.sin(t)**2
        y=np.cos(t)**2
        l=np.sin(t)*np.cos(t)
        a,b=sorted((np.arcsin(min(Rmax,np.sqrt(y/x))/Rmax),np.arcsin(min(Rmax,np.sqrt(x/y))/Rmax)))
        for lo,hi in ((0,a),(a,b),(b,np.pi/2)):
            if hi==lo:continue
            u=lo+(hi-lo)*z[:,None]
            R=Rmax*np.sin(u)
            D=1+R**2
            delta=2*x-1-2*l*R*cs
            B=2*(1-(delta/np.sqrt(D))**2)/D
            kp=np.sqrt((x*R-l)**2+2*x*R*l*(1+cs))
            km=np.sqrt((y*R-l)**2+2*y*R*l*(1-cs))
            a1=(1+np.sqrt(1-v*D))/np.sqrt(v)
            a0=D/a1
            def W(k,r):
                return 2*k*(np.arctan(r*a1/k)-np.arctan(r*a0/k))
            J=(B*(W(kp,x)+W(km,y))*R-2*(x*x+y*y)*W(R,1)/R)*Rmax*np.cos(u)
            tot+=(4*l*h*(hi-lo))*(w@J@w)
    return 2*float(tot)

def corner(lam,a,beta):
    c=lam**a
    b=lam**beta
    t=b/c
    i=mp.matrix([1,0,0,1])/2
    j=mp.matrix([-1,0,0,1])/2
    g=c*mp.matrix([1-2*t,2*mp.sqrt(t*(1-t)),0,1])/2
    p=mp.matrix([-3,0,4,5])/30
    k=mp.matrix([0,-4,-3,5])/60

    _,soft=dak(i,g,k*lam)
    return boost([i,j,p*lam,k*lam,g]),b*c,lam,float(soft[3]/lam)

def rotated_limit():
    p=mp.matrix([-3,0,4,5])/30
    k=mp.matrix([0,-4,-3,5])/60
    i=mp.matrix([1,0,0,1])/2
    j=mp.matrix([-1,0,0,1])/2
    def bw(p,k):
        w=mdot(p,k)
        a,b=mdot(i,p),mdot(j,p)
        A,B=mdot(i,k),mdot(j,k)
        return 2*(w*(a+A)*(b+B)-(a*B-b*A)**2)/(w**2*(a+A)**2*(b+B)**2)*2*(a*b/(a+b)+A*B/(A+B))
    def rotate(p,k):
        ax=(p+k)[:3]
        ax=ax/mp.norm(ax)
        q=mp.matrix([*(ax*mp.fdot(ax,p[:3])+ref.cross(ax,p[:3])),p[3]])
        return q,p+k-q
    r,t=rotate(p,k)
    return -(bw(r,t)-bw(p,k))/8

def matching(prog):
    configs=[(a,b) for a in ('.25','.60') for b in ('.82','1.2','1.85')]
    ts=[(L,a,b,corner(mp.mpf(10)**-L,mp.mpf(a),mp.mpf(b))) for L in (10,15) for a,b in configs]
    target0=Q(6,5)*target()
    scale=mp.mpf(target0.numerator)/target0.denominator
    rows=[[L,float(a),float(b),E] for L,a,b,(_,_,_,E) in ts]
    for mode in (0,2):
        ys=ref.evaluate(prog,[t[3][0] for t in ts],mode)
        for row,(_,_,_,(_,bc,lam,_)),(rr,s,d) in zip(rows,ts,ys):
            row.append(float(bc*lam**3*(rr-s-d)/scale))
    return dict(columns=['minus_log10_lambda','alpha','beta','E_second_over_lambda',
                         'normalized_unrotated','normalized_sqrt_switch'],
                reference=str(target0),asymptotic_rotated_shift=float(rotated_limit()/scale),rows=rows)

def shell():
    # Only the strictly ordered logarithmic triangle, two reflected corners.
    prev=json.loads((ROOT/'results/v5soft.json').read_text())['main']
    angular=[[n,cut(n)] for n in (32,64,96)]
    coeff=angular[-1][1]/16
    def F(i):return 10**(-i/2)*(i*np.log(10))**2
    out=[[i,coeff*(F(i)-F(i+1)),prev['avg'][i-6][0],prev['se'][i-6][0]]
         for i in range(6,14)]
    return dict(v_min=.03,integrals=angular,ordered_coefficient=coeff,
                columns=['j','ordered_double_log_only','v5soft_mean','v5soft_se'],rows=out)

def check(prog):
    tests=[]
    for scale in (3,5,7):
        for ang in (3,5,7):
            for sign in (-1,1):
                lam=mp.mpf(10)**-scale
                theta=sign*mp.mpf(10)**-ang
                P=near_axis(lam,theta)
                pole=angular_term(P)*lam**3
                tests.append((boost(P),1,lam,(theta,pole)))
    rows=[]
    for val,(_,_,lam,(theta,pole)) in zip(scaled(prog,tests),tests):
        rows.append([float(a) for a in (lam,theta,val,pole,val-pole)])
    tests=[]
    jets=[]
    for k in (2,3,4,5):
        t=Q(1,10**k)
        a=ray(t)
        b=mp.mpf(a[3].numerator)/a[3].denominator
        jets.append(float(Q(jet.jet(a)['residual'][1])*a[3]))
        for div in (10,100000):
            lam=b/div
            tests.append((jet.boost(approxb(t),lam),b,lam,div))
    hard=[[float(b),1/div,float(val)] for val,(_,b,lam,div) in zip(scaled(prog,tests),tests)]
    angle=[[n,project(n)] for n in (12,24,48,96)]
    return dict(matching=matching(prog),shell=shell(),mapped_columns=['lambda','theta','lambda3 K','lambda3 pole','lambda3 remainder'],
                mapped=rows,hard_columns=['b','lambda/b','b lambda3 K'],hard=hard,
                hard_b_times_exact_jet=jets,hard_target=str(target()),hard_limit=float(target()),
                angular_integral=angle,analytic=-5*np.pi**2/16)

def run():
    old=v5ad4.WORK
    try:
        v5ad4.WORK=ROOT/'build/v6ds'
        with mp.workdps(72):
            return check(ref.build(True))
    finally:
        v5ad4.WORK=old

if __name__=='__main__':
    out=run()
    (ROOT/'results/v6ds_check.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
