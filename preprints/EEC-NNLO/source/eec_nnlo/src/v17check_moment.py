"""C-parameter test of bare RR double pole. Two Dalitz charts and a Mellin test."""
import itertools
import numpy as np
from scipy.special import roots_legendre,spence
from v17check_double import mp,s,R,expressions,arg,Z2,root,names,json,identical,load
from moments import cparam,CF,CA,F
def grid(n):
    x,w=roots_legendre(n)
    u=(1+x)/2;v=(1-x)/2
    p=u**4+v**4
    return u**4/p,v**4/p,w*2*(u*v)**3/p**2
def dalitz(n,ordered):
    x,y,g=grid(n)
    r,s0=x[:,None],x[None,:]
    if ordered:
        h=1/(1+r+r*s0);a=r*h;b=s0*a;jac=r*h**3
        cases=itertools.permutations((a,b,h))
    else:
        cases=[(r*y[None,:],r*s0,y[:,None])];jac=r
    fn=s.lambdify((*arg,Z2),expressions(),'numpy',cse=True)
    out=np.zeros(5)
    for a,b,h in cases:
        aa=b+h;bb=a+h;hh=a+b
        wt=g[:,None]*g[None,:]*jac*6*a*b*h/(aa*bb*hh)
        logs=[np.log(t) for t in (a,b,h)]
        d=[spence(t) for t in (a,b,h)]
        ds=[d[i]+d[j]+logs[i]*logs[j]-np.pi**2/6 for i,j in ((0,1),(1,2),(2,0))]
        row=fn(a,b,h,aa,bb,hh,*logs,*ds,np.pi**2/6)
        out+=[np.sum(wt*q) for q in row]
    return out
def exchange(n):
    x,y,w=grid(n)
    # Complement handled by y at the upper end so very small y never produces x=1.
    mp.dps=28
    return float(mp.fsum(6*c*t*(1-t)*identical(t) for t,c in zip((mp.mpf(a) if a<b else 1-mp.mpf(b) for a,b in zip(x,y)),w)))
def run():
    mom=cparam(2)
    B=[s.Poly(mom,CF,CA,F).coeff_monomial(k) for k in (CF**2,CF*CA,CF*F)]
    ff,fa,nf=map(float,B)
    def calc(n,ordered,x):
        return dalitz(n,ordered)+[2*ff-4*x,2*(ff+fa+3*x),2*fa-2*x,4*nf,0]
    xa=exchange(48);xb=exchange(80)
    v1=calc(64,False,xa);v2=calc(120,True,xb)
    src=load('v17check')
    def fermion(x):
        t,q,h,g=x
        return [(13*h+7*g-7*q)/3-R(31,9)*t,(-h+3*g-q)/2-R(25,9)*t]
    angle=fermion(list(map(s.sympify,src['basis'])))
    exact=fermion(list(map(s.sympify,src['basis_moment'])))
    exact[0]+=4*B[-1]
    exact=list(map(s.expand,exact))
    print('X',xa,xb,'C',v2,'delta',v1-v2,'fermion',exact,'diff',v2[3:]-np.array(exact,float))
    assert max(abs(v1-v2))<2.e-6 and max(abs(v2[3:]-np.array(exact,float)))<1.e-8
    return dict(scope='C-parameter weight 6z(1-z), only epsilon^-2 bare RR. Exact FFf angle needs +4 B_Ff; exact moments already include it.',
        colors=names,exchange=[xa,xb],coarse=v1.tolist()+[0,0],fine=v2.tolist()+[0,0],fermion_angle_without_B=angle,fermion_exact=exact)
if __name__=='__main__':
    (root/'results/v17check_moment.json').write_text(json.dumps(run(),indent=1,default=str)+'\n')
