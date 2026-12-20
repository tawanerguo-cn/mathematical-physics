"""Back-to-back leading power of the identical-exchange vacuum-polarization piece."""
from collections import defaultdict
import sympy as s
from abmom_exact import x,r,q,add,times
from exch_small import integrate,finish,OUT
import mpmath as mp
import numpy as np
from scipy.special import spence
from exch import points
import json

def fixed():
    # w log w / v and Li2(B). Use B as the outer coordinate.
    out=defaultdict(int)
    add(out,times({(1,):1},{(0,):1}),-4*r*(1-r))
    add(out,times({(0,1):1},{(0,):1}),-4*r*(1+r**2)/(1+r))
    return finish(out)

def exact():
    X,Y,L,A10,Q1,QQ,R,S,T=syms=s.symbols('X Y L A10 Q1 QQ R S T')
    A=1-x; B=x*(1-r); C=x*r; v=x; u=1-C
    w=A+C; k=(1+B**2)/(2*u*v); Z=(1-r)/u
    lz=S-L
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*lz
    HD=(L-1)*H+(2*u*Z/v-2*k)*lz-k*lz**2
    KD=(L-1)*H-2*k*lz-2*u/v*(1-Z)*(R+Y-L)+2*k*(-T+R*L+Q1-QQ)
    KEv=(-w+2*r+2*A*(1-r)*(Y+S))/v+k*(2*(Y+S)*X+s.zeta(2)-2*A10+X**2-(X+S)**2/2)
    V=2*HD+2*(2*A*Y+B*(X+S))*H-4*C*KD-4*B*KEv
    extra=((1,0),(q,1),(q,q))
    p=integrate(H,syms,extra)
    print('p',p,p.evalf(30),flush=True)
    fixed_part=fixed()
    print('fixed',fixed_part,fixed_part.evalf(30),flush=True)
    j=s.expand(integrate(V,syms,extra)+fixed_part)
    print('j',j,j.evalf(30),flush=True)
    b=s.expand(-p/2)
    c=s.expand(-(j-10*p/3)/3)
    print('b,c',b,c,c.evalf(30),flush=True)
    return p,j,b,c

def angular(A,C):
    B=1-A-C
    u=1-C;v=1-A;w=A+C;k=(1+B**2)/(2*u*v);Z=B/(u*v)
    pj=C/(w*v)
    pd=A/(w*u)
    def phid(t):
        return -2+(2*Z-1)*v/u-mp.sign(t-Z)*u/v+(1+mp.sign(t-Z))*k/t
    def phie(t):
        return w*((1/v-k/(1-w*t))*mp.sign(t-pj)+(1/u-k/(1-w*t))*mp.sign(t-pd))
    L=mp.log(Z)
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*L
    KD=(mp.log(u)-1)*H-2*k*L-2*u/v*(1-Z)*mp.log(1-Z)+2*k*(mp.polylog(2,Z)-mp.zeta(2))
    def ke(v):
        A=1-v
        return ((-w*(1+mp.log(w))+2*(1-B/v)+2*A*B/v*mp.log(A*B/v))/v+
                k*(2*mp.log(A*B/v)*mp.log(v)+2*mp.polylog(2,A)+mp.log(v)**2+
                   mp.polylog(2,B)-mp.zeta(2)-mp.log(B)**2/2))
    KE=ke(u)+ke(v)
    # Reflect to avoid taking log(1-t) directly near t=1.
    ref=[mp.quad(lambda t:phid(1-t)*mp.log(u*t),[0,1-Z,1]),
         mp.quad(lambda t:phie(1-t)*mp.log(w*t),sorted([0,1-pd,1-pj,1]))]
    ans=[KD,KE]
    dev=max(abs(a-b) for a,b in zip(ref,ans))
    return dict(exact=ans,direct=ref,integrated_dev=dev)

def simplex(n):
    def grid():
        x,w=np.polynomial.legendre.leggauss(n)
        t=(x+1)/2
        h=t**5/2
        wt=t**4*w*5/4
        return np.r_[h,1-h],np.r_[1-h,h],np.r_[wt,wt]
    x,xc,w0=[i[:,None] for i in grid()]
    r,rc,w1=grid()
    A=xc; B=x*rc; C=x*r; v=x; u=A+B
    w=A+C; k=(1+B**2)/(2*u*v); Z=rc/u
    L=np.log(Z);Lc=np.log(r*A/u)
    H=-2+(2*Z-1)*(u/v+v/u)-2*k*L
    HD=(np.log(u)-1)*H+(2*u*Z/v-2*k)*L-k*L**2
    KD=(np.log(u)-1)*H-2*k*L-2*u/v*(1-Z)*Lc+2*k*(spence(r*A/u)-np.pi**2/6)
    KEv=((-w*(1+np.log(w))+2*r+2*A*rc*np.log(A*rc))/v+
         k*(2*np.log(A*rc)*np.log(v)+2*spence(v)+np.log(v)**2+
            spence(w)-np.pi**2/6-0.5*np.log(B)**2))
    V=2*HD+2*(2*A*np.log(A)+B*np.log(B))*H-4*C*KD-4*B*KEv
    p=np.sum(w0*w1*x*H)
    j=np.sum(w0*w1*x*V)
    return dict(p=p,j=j,b=-p/2,c=-(j-10*p/3)/3)

def main():
    mp.mp.dps=44
    p,j,b,c=exact()
    assert s.expand(b+s.Rational(13,8)-s.pi**2/4+s.zeta(3))==0
    result=dict(meaning='(1-z) C_X = (4/3) b log(1-z) + c + o(1), CF (CA-2 CF) TF nf stripped, mu=Q.',
                exact=dict(p=p,j=j,b=b,c=c),decimal=dict(b=b.evalf(42),c=c.evalf(42)))
    tests={}
    for t in [('.2','.3'),('.37','.55'),('.045','.19')]:
        a=angular(*map(mp.mpf,t))
        print(t,a['integrated_dev'],flush=True)
        assert a['integrated_dev']<mp.mpf('1e-32')
        tests[','.join(t)]=a
    result['angular']=tests
    result['simplex']={n:simplex(n) for n in [12,24,48,72,96]}
    print(result['simplex'][96],flush=True)
    assert abs(result['simplex'][96]['c']-float(c))<1e-11
    b=mp.mpf(str(b.evalf(45)))
    grid={}
    for n in (32,48,60):
        rows=points(['0.999','0.9999','0.99999','0.999999'],n,6)
        check={}
        for z,y in rows.items():
            t=1-mp.mpf(z)
            check[z]=dict(tB=t*y['B'],tB_NLO_error=t*y['B_abs_dev'],tC_minus_log=t*y['C']-4*b*mp.log(t)/3)
        print(n,check['0.999999']['tC_minus_log'],flush=True)
        grid[n]=check
    result['full_four_body_n_power6']=grid
    (OUT/'exch_back.json').write_text(json.dumps(result,indent=2,default=str)+'\n')

if __name__=='__main__': main()
