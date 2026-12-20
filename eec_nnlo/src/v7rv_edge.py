"""Derivative of the DAK conversion after azimuthal averaging.
Columns are d/dL at p=logistic(-L), p=logistic(L), respectively.
The first pair uses K_a/L^3, the second (K_d-K_a)/L^2 with derivatives
taken on K only. The finite log box is a numerical test of the proof.
"""
from fractions import Fraction as Q
import json
from v7rv import ROOT, regular
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.special import expit
from scipy.stats import qmc
import numpy as np

r=np.linspace(0,1,1001)
reg=CubicSpline(r,regular(r))

def h(x,L,tail=40):
    """Measure-weighted Poisson averages for one array of Sobol coordinates."""
    U,V,w=x.T
    U=U*(L+tail);V=V*(L+tail)
    u=np.exp(-U);v=np.exp(-V)*(1-u);k=(1-u)*(1-np.exp(-V))
    b=v/(u+v);y=u/(u+v)
    R=np.sqrt(1+4*b*y*u*v/k)
    m2=b*v+k*(1+R-2*b*v)/(2*(u+k))
    n1=y*u+k*(1+R-2*y*u)/(2*(v+k))
    m1=b*b*u*v/m2;n2=y*y*u*v/n1
    p=expit(-L);q=expit(L)
    cw=np.cos(.5*np.pi*w)**2
    sw=np.sin(.5*np.pi*w)**2
    def poles(X,Y):return ((np.sqrt(X)-np.sqrt(Y))**2,(np.sqrt(X)+np.sqrt(Y))**2,np.sign(X-Y),np.sqrt(X*Y))
    def pp(p,q):
        I=poles(m1*q,n1*p);K=poles(m2*q,n2*p)
        def one(P):
            D=P[0]*sw+P[1]*cw
            s=P[0]*sw/D
            a=I[0]+4*I[3]*s
            c=K[0]+4*K[3]*s
            z=2*np.sqrt(a*c)/(a+c)
            return P[2]*(np.log(2/z)-reg(z))
        return one(I)+one(K)
    A=(2*k+u*u+v*v)
    E=(u*v*(2.5-u-v/2)-u**3)
    a=pp(p,q);b=pp(q,p)
    return np.stack([A*a/L**3,-A*b/L**3,E*a/L**2,-E*b/L**2])*(L+tail)**2


def edge_integral():
    def w(x):
        r=(1-x)**2/x
        return 1/(2*r*x*x)*(1-x*x)*(x*x*(1+x*x)/(1+x)-(1 if r<1 else 0))
    H=quad(w,0,1,points=[.5*(3-np.sqrt(5))])[0]
    W=quad(lambda x:((1-x)*(1+(1-x)**2)-2)/(2*x),0,1)[0]
    J=quad(lambda x:(1+x*x)/2,0,1)[0]
    return [H,W,J]

def exact():
    # The radial measure is 2 * area * lambda dlambda.
    area=Q(1,4)+Q(1,12)
    da=4*area/3
    dp=-Q(1,3)/6
    dm=-Q(1,3)/2
    norm=Q(1,2)*(Q(1,2)+Q(1,4))
    logw=Q(1,2)*sum(Q(c,(i+1)**2) for i,c in enumerate([2,-5,3,-2]))
    # Two front profiles from the H and W / V measurements.
    f=Q(-4,2)+Q(3,4)-Q(1,6)
    bd=f+Q(2,3)
    ba=2*bd
    fifth=da/20
    fourth=(bd-ba)*da/4+dm/12
    # K_a = da L^4/4 + ca L^3 + o(L^3). The two hard strips have slopes 3 and 1.
    col=Q(1,2)-2
    ca=(-2*area+col*(Q(1,6)+Q(1,2)))/3
    loga=(Q(1,4)+Q(1,16))/2
    a4=ca/4+ba*da/4
    d4=ca/4+dm/12+bd*da/4
    return dict(Ka_L3=str(ca),B_L3=str(-(ca*norm+da*loga)/2),
                btb_A_L4=str((2*d4-a4)/8),btb_B_L4=str(-a4/4),btb_A_L5=str(fifth/8),btb_B_L5=str(-fifth/4),
                btb_2A_plus_B_L4=str(fourth/2),bd=str(bd),ba=str(ba),area=str(area),derivative_limits=list(map(str,[da,da,dp,dm])),
                norm=str(norm),logw=str(logw),A_L3=str((da*logw+norm*dm/3)/4),
                B_L4=str(-norm*da/8))
def run():
    results=[]
    for L in [4,8,16,32,64,100,160]:
        for tail in (32,48):
            data=[]
            for seed in range(7700,7708):
                x=qmc.Sobol(3,bits=52,seed=seed).random_base2(16)
                data.append(h(x,L,tail).mean(1))
            r=dict(L=L,box=L+tail,mean=np.mean(data,0).tolist(),
                   se=(np.std(data,0)/np.sqrt(7)).tolist(),replicas=np.array(data).tolist())
            print(L,L+tail,r['mean'],flush=True)
            results.append(r)
    obj=dict(exact=exact(),front_quadrature=edge_integral(),power=16,seed_start=7700,columns=['a_p0','a_p1','d-a_p0','d-a_p1'],records=results)
    (ROOT/'results/v7rv_edge.json').write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
if __name__=='__main__':run()
