"""Distinguished-boundary certificate for the two-dimensional PP interference."""
import json
from pathlib import Path
from flint import arb,acb,ctx
ROOT=Path(__file__).resolve().parents[1]

def ellipse(rho,m):
    # One half of each arc on either side of (2j+1)*pi/m.
    a=(rho+1/rho)/4
    b=(rho-1/rho)/4
    for j in range(m):
        angle=arb(2*j+1,1)/m
        yield acb(arb(1)/2-a*angle.cos_pi(),b*angle.sin_pi())

def atoms(z,q,side,p,r,original=False):
    e=1-z
    X=q*p*(r if side==2 else 1)
    D=1-z*X
    Y=(1-X)/D if original else 1-e*X/D
    if side==0:
        t=r/2
        s=1-t
    else:
        s=p*(r if side==1 else 1)/2
        t=1-s
    g=z*X*Y
    d=1-g
    R=1-g*t
    A=1-z*Y*t if original else e/D+z*Y*s
    B=1-z*X*t if original else D+z*X*s
    b=1-X*t
    a=1-Y*t if side==0 else (r/2+e*q*t/D if side==1 else .5+e*q*r*t/D)
    factors=[D,Y,d,R,A,B,b,a,s if side==0 else t]
    if side==0:
        complements=[s,R,a,b,s*R/a,s*R/b]
    else:
        complements=[t,R,Y*t,(q*t*A if side==1 else R/2)/a,b,Y*t*B/b if original else Y*t*(z+e/b)]
    return factors,complements

def mobius(x,k):
    d=k+(1-k)*x
    if k<arb('.7'):return (1-k/d)/(1-k),d
    return x/d,d

def boxes(z,side,rho,m,scales=(1,1)):
    if m%2 or m<4 or not rho>1:raise ValueError('need even arc count and rho>1')
    q=1/(1+(1-z).sqrt())
    pts=list(ellipse(rho,m))
    # Simultaneous conjugation suffices; keep the full second circle.
    ker=[[arb(99999),arb(0)] for _ in range(11)]
    Q=arb(1)
    extended=set()
    hp=hr=arb(1)
    k,l=map(lambda x:arb(str(x)),scales)
    for x in pts[:m//2]:
        p,dx=mobius(x,k)
        hp=hp.max(abs(p).upper())
        for y in pts:
            r,dy=mobius(y,l)
            hr=hr.max(abs(r).upper())
            aa,dd=atoms(z,q,side,p,r,scales==(1,1))
            for j,v in enumerate(aa+[dx,dy]):
                if not v.real>0:return False,('factor',j,v)
                h=ker[j]
                h[0]=h[0].min(v.real.lower())
                h[1]=h[1].max(abs(v).upper())
            for j,v in enumerate(dd):
                if j==3 and side!=0 and scales!=(1,1):
                    # The complement t*q*A/a0 or R/(2*a0) is nonzero by
                    # construction. It need not remain in the right half-plane.
                    _,_,_,R,A,_,_,a,t=aa
                    arg=R.arg()-a.arg() if side==2 else t.arg()+A.arg()-a.arg()
                    if not abs(arg)<arb('.99')*arb.pi():return False,('argument',j,arg)
                    if not v.real>0:extended.add(j)
                    continue
                if not v.real>0:return False,('complement',j,v)
                Q=Q.max(abs(1-v).upper()/arb(1).min(v.real.lower()))
    if side!=0 and scales!=(1,1):
        lo,hi=ker[7]
        low=ker[3][0]/(2*hi) if side==2 else q*ker[8][0]*ker[4][0]/hi
        high=ker[3][1]/(2*lo) if side==2 else q*ker[8][1]*ker[4][1]/lo
        # For |arg D|<=0.99*pi, |1-w+wD|>=0.01 min(1,|D|), 0<=w<=1.
        Q=Q.max((1+high)*(100 if extended else 1)/arb(1).min(low))
    return True,(ker,Q,hp,hr)

def norm(z,side,rho,m,scales=(1,1)):
    ok,ker=boxes(z,side,rho,m,scales)
    if not ok:raise ValueError(ker)
    bounds,li,hp,hr=ker
    if scales==(1,1):hp=hr=(2+rho+1/rho)/4
    q=1/(1+(1-z).sqrt())
    k0,l0=map(lambda x:arb(str(x)),scales)
    t=hr/2 if side==0 else 1+hp*(hr if side==1 else 1)/2
    X=q*hp*(hr if side==2 else 1)
    M=q*(hp if side==0 else hr if side==2 else 1)
    L=arb(1).max(-z.log()).max(-q.log()).max(abs(l0.log()))
    for lo,hi in bounds:
        L=L.max(-lo.log()+arb.pi()/2).max(hi.log()+arb.pi()/2)
    (D,_),(_,Y),(d,dm),(R,_),(A,_),(B,_),(b,bm),(a,am),(s,_),(dx,_),(dy,_)=bounds
    pref=q*(1/(2*s) if side==0 else 1)*(M*Y/(a*b))**2*dm/(3*D*R)
    data=json.loads((ROOT/'data/v20ab_hpol.json').read_text(encoding='utf-8'))
    C=arb(0)
    for group in data.values():
        c,w,r,j,l,k=group['den']
        n=sum(abs(v)*X**i*t**o*z**p for i,o,p,v in group['terms'])
        C+=n*arb(1).max(hp*am)**w*bm**r/(D**c*A**j*B**l*d**k)
    # Norm in the two formal logarithms = sum of moduli of their coefficients.
    # All scalar loop basis elements bounded at once, including logarithmic factors.
    if scales==(1,1):return pref*C*(8+8*li+100*L**2)*(1+3*L)
    jac=k0*l0/(dx**2*dy**(1 if side==1 else 2))
    return pref*C*(8+8*li+100*L**2)*(1+L)**2*(1+4*L)*jac

def tail(rho,n,M,side):
    # Gauss-Chebyshev aliasing in the two variables. Regular log moments
    # are <= i!, and log^j(y)/y plus moments <= 2 j! l^2 for mode l.
    q=1/rho
    u=1/(1-q)
    if side!=1:
        return 4*M*4*(2*q**n*u**2)
    S=q*(1+q)*u**3
    Sn=q**n*(n*n*u+2*n*q*u*u+S)
    return 4*M*(8*(q**n*u*S+u*Sn)+16*(2*q**n*u*u))

if __name__=='__main__':
    import sys,time
    with ctx.workdps(30):
        z=arb(sys.argv[1]);rho=arb(sys.argv[2]);m=int(sys.argv[3])
        for side in range(3):
            t=time.time()
            try:
                M=norm(z,side,rho,m)
                n=8
                while not tail(rho,n,M,side)<arb('1e-18'):n+=4
                print(side,M.str(4),n,time.time()-t,flush=True)
            except ValueError as exc:print(side,str(exc),flush=True)
