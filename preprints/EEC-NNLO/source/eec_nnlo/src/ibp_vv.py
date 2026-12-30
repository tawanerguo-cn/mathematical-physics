"""CDR unintegrated and angular a^3 three-body non-singlet poles, no endpoint deltas."""
from __future__ import annotations
import functools
import json
import sympy as s
import mpmath as mp
from ibp_insertions import logz,ell,p,u as zeta3
from ibp_poles import F,C,f,OUT,e,basis,color_table

def bubble(l):
    """Bub(s) / common i/(16 pi^2), MSbar factor and time-like real part included."""
    c=7*mp.pi**2/12
    d=7*mp.zeta(3)/3
    r2=4-2*l+l*l/2
    r3=8-4*l+l*l-l**3/6
    r4=2*r3+l**4/24
    return 1,2-l,r2-c,r3-(2-l)*c-d,r4-c*r2-d*(2-l)+73*mp.pi**4/1440

def box(y,z,w,second=False):
    """(1-2 eps) Box6(y,z,1) from the one-mass box, w=1-y-z."""
    def term(x,h):
        l1=-mp.log1p(x)
        l2=mp.polylog(2,-x)
        l3=mp.polylog(3,-x)
        result=(l2-h*l1,l3-h*l2+h*h*l1/2)
        if second:
            result+=(mp.polylog(4,-x)-h*l3+h*h*l2/2-h**3*l1/6-7*mp.pi**2*result[0]/12,)
        return result
    a=term(w/z,mp.log(y))
    b=term(w/y,mp.log(z))
    c=term(w/(y*z),0)
    return tuple((a[i]+b[i]-c[i])/w for i in range(len(a)))

def hard(y,z,w,check=True,second=False):
    """Finite one-loop hard interference and first one or two eps coefficients. CF and CA channels."""
    ly,lz,lw=map(mp.log,(y,z,w))
    b0,b1,b2,b3=map(bubble,(mp.mpf(0),ly,lz,lw))
    c1,c2,c3=box(y,z,w,second),box(w,z,y,second),box(w,y,z,second)
    f0=y/z+z/y+2*w/(y*z)
    f1=-y/z-z/y-2
    # f_1 and f_2 from hep-ph/0112081 (4.13)--(4.14).
    def raw(y,z,by,bz,bw,c2):
        l=y+w
        r=y+z
        def linear(terms,B,D):
            # coefficients [eps^(-1),eps^0,eps^1,eps^2,eps^3] multiply the bubble
            out=[mp.mpf(0)]*(5 if second else 4)
            for bub,coeff in terms:
                for j,x in enumerate(coeff):
                    for i in range(len(out)-j):
                        out[i+j]+=x*bub[i]
            out[2]+=D[0]*B[0]
            out[3]+=D[1]*B[0]+D[0]*B[1]
            if second: out[4]+=D[2]*B[0]+D[1]*B[1]+D[0]*B[2]
            return out
        a=1/(y*z)
        b=y/z
        c=1/z
        d=y/(l*l)
        g=y/l
        h=1/l
        A=linear([
            (b0,(0,-3*a-3*b+6*c-d-3*g+4*h,a+4*b-2*c+d+4*g-3*h,2*a+b-4*c+g-3*h,-2*b-2*g-2*h)),
            (by,(-4*a-2*b+4*c,12*a+8*b-12*c,-8*a-10*b+8*c,4*b)),
            (bz,(-2*b+4*c,8*b-12*c+d+3*g-4*h+4,-10*b+9*c-d-5*g+3*h-9,3*b-c+3*h+6,b+2*g+2*h-1))
        ],c1,(-8*c-2*y*b+6*b-2*z+4+2*a,8*c+4*y*b-8*b+2*z-3-2*a,-2*y*b+2*b-8*z+3))
        B=linear([
            (b0,(0,3*a+3*b-6*c-2/r**2+d+3*g-2*h,-a-4*b+2*c+2/r-d-4*g-h,-2*a-b+4*c-g+5*h,2*b+2*g+2*h)),
            (bw,(2*a+2*b-4*c,-6*a-8*b+12*c+2/r**2-4,4*a+10*b-8*c-4/r+10,-4*b-4)),
            (bz,(0,-d-3*g+2*h+2,c+d+5*g+h-7,-b-c-5*h+2,b-2*g-2*h+3))
        ],c2,(8-4*(1-y)*c-4*r-2*y*b,-4+4*(1-y)*c+4*r+4*y*b,-6*r-2*y*b))
        return A,B
    v1=raw(y,z,b1,b2,b3,c2)
    v2=raw(z,y,b2,b1,b3,c3)
    out=[]
    for i,(q2,q1) in enumerate(((-2,ly+lz-mp.mpf('1.5')),(1,mp.mpf('1.5')-lw))):
        vals=[]
        acc=mp.mpf(0)
        for a,b in zip(v1[i],v2[i]):
            acc+=(a+b)/2
            vals.append(acc)
        if check:
            assert abs(vals[0]-q2*f0)<mp.sqrt(mp.eps)*(1+abs(f0))
            assert abs(vals[1]-q2*f1-q1*f0)<mp.sqrt(mp.eps)*(1+abs(f0))
        out.append((vals[2]-q1*f1,)+tuple(vals[3:]))
    return tuple(-2*x for x in out[1]),tuple(x+y for x,y in zip(*out))

def antenna_h0(y,z,w):
    """Alternative from hep-ph/0505111 (5.11)-(5.15) plus the virtual two-leg factor."""
    def R(x,y):
        return mp.log(x)*mp.log(y)+mp.polylog(2,1-x)+mp.polylog(2,1-y)-mp.pi**2/6
    Ly,Lz,Lw=map(mp.log,(y,z,w))
    f0=y/z+z/y+2*w/(y*z)
    l=-4+7*mp.pi**2/6-R(y,z)-(Ly**2+Lz**2)/2
    r=-4+7*mp.pi**2/12-R(w,y)-R(w,z)-Lw**2/2
    l=l*f0+1
    r=r*f0+2*w/(y+z)+2*Lw*(2*w/(y+z)+w*w/(y+z)**2)
    for a,b,h in ((y,z,Ly),(z,y,Lz)):
        l+=(w+b)/(2*a)-a/(2*(w+a))+h*(2-a*b/(2*(w+b)**2)+2*(a-b)/(w+b))
        r+=-(w+b)/(2*a)+w/(2*(w+a))+h/2*(w*a/(w+b)**2+(4*w+a)/(w+b))+R(w,a)*(2*w+a)/b
    return 2*r,l-r

colors=(F**3,F**2*C,F*C**2,F**2*f,F*C*f,F*f**2)

@functools.lru_cache(1)
def generator():
    L1,L2,t0,t1,t2,t3,h0,h1,g0,g1=s.symbols('L1 L2 T0 T1 T2 T3 h0 h1 g0 g1')
    q,r=logz(2,1,ell)
    prod=s.expand((q*q/2+r).subs(ell,2*F*L1+C*L2))
    v=s.expand(q.subs(ell,2*F*L1+C*L2))
    coeffs=[]
    for i in range(-4,0):
        weight=sum(prod.coeff(e,i-j)*a for j,a in enumerate([t0,t1,t2,t3]))
        weight+=v.coeff(e,i)*(F*h0+C*g0)+v.coeff(e,i-1)*(F*h1+C*g1)
        poly=s.Poly(F*weight,F,C,f)
        coeffs.extend(poly.coeff_monomial(c) for c in colors)
    return s.lambdify((p,zeta3,L1,L2,t0,t1,t2,t3,h0,h1,g0,g1),coeffs,'mpmath',cse=True)

def pole_density(y,z,w):
    h,g=hard(y,z,w,check=False)
    ly,lz,lw=map(mp.log,(y,z,w))
    a=-ly-lz-lw
    p=mp.pi**2
    u=mp.zeta(3)
    m1=a
    m2=a*a/2-p/12
    m3=a**3/6-p*a/12-u/3
    f0=y/z+z/y+2*w/(y*z)
    f1=-y/z-z/y-2
    return generator()(p,u,lw,ly+lz-lw,f0,m1*f0+f1,m2*f0+m1*f1,m3*f0+m2*f1,
                       h[0],h[1]+a*h[0],g[0],g[1]+a*g[0])

def angular(z,invstep=18,T=4):
    """Double-exponential quadrature, returning six NS coefficients through eps^-1."""
    z=mp.mpf(z)
    if not 0<z<1: raise ValueError('requires 0<z<1')
    result=[mp.mpf(0)]*24
    for i in range(-T*invstep,T*invstep+1):
        v=mp.mpf(i)/invstep
        r=mp.exp(-mp.pi*mp.sinh(v))
        t=1/(1+r)
        tm=r/(1+r)
        dw=mp.pi*mp.cosh(v)*tm*t/invstep
        den=tm+(1-z)*t
        y=tm/den
        fac=dw*t*t*y*y/(2*den)
        a=(1-z)*t/den
        b=z*t*y
        # PP and one of the conjugate qg channels
        for x,d,m in ((a,b,1),(b,a,2)):
            for j,h in enumerate(pole_density(x,tm,d)):
                result[j]+=m*fac*h
    return {str(c):tuple(result[i+6*k] for k in range(4)) for i,c in enumerate(colors)}

def box_direct(y,z,w):
    # Integrate the 6D box with Feynman parameters
    # x1+x2=s, x3+x4=1-s, x1/s=t, x3/(1-s)=u.
    # polynomial = s(1-s) [t u y+(1-t)(1-u)z+t(1-u)].
    # Integrate s,u exactly, t numerically.
    def kernel(t,j):
        a=t*y
        b=z+(1-z)*t
        if j==0: return mp.log(b/a)/(b-a)
        return -(mp.log(b)**2-mp.log(a)**2)/(2*(b-a))
    return tuple(-mp.quad(lambda t: kernel(t,j),[0,mp.mpf('.25'),1]) for j in (0,1))

def local_checks():
    cases={}
    for a,b in [('.2','.35'),('.11','.05'),('.44','.4'),('.3','.3'),('.002','.92')]:
        y,z=map(mp.mpf,(a,b))
        w=1-y-z
        h=hard(y,z,w)
        ref=antenna_h0(y,z,w)
        dev=max(abs(x[0]-q) for x,q in zip(h,ref))
        direct=box_direct(y,z,w)
        boxdev=max(abs(x-q) for x,q in zip(box(y,z,w),direct))
        assert max(dev,boxdev)<mp.mpf('1e-29')
        cases[a+','+b]=dict(H_CF_CA=h,antenna_h0=ref,dev=dev,box_direct=direct,boxdev=boxdev)
    return cases

def main():
    mp.mp.dps=40
    local=local_checks()
    t=color_table()['VV']
    syms=s.symbols('A A1 W H')
    func={k:s.lambdify(syms,v,'mpmath') for k,v in t.items()}
    rows={}
    for x in ('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99'):
        grid=24 if mp.mpf(x)>=mp.mpf(".9") else 18
        vals=angular(x,grid)
        vals2=angular(x,grid-6)
        err=max(abs(a-b) for k in vals for a,b in zip(vals[k],vals2[k]))
        high=basis(x)
        test=max(abs(a-b) for k in vals for a,b in zip(vals[k],func[k](*high)))
        ff=vals['CF*f**2']
        ferr=max(abs(a-b) for a,b in zip(ff[2:],(4*high[0]/9,4*high[1]/9)))
        print(x,mp.nstr(err,5),mp.nstr(test,5),mp.nstr(ferr,5),mp.nstr(vals['CA**2*CF'][-1],17),flush=True)
        assert test<mp.mpf('1e-17') and ferr<mp.mpf('1e-17')
        rows[x]=dict(coeff=vals,grids=[grid,grid-6],grid_delta=err,high_two_delta=test,nf2_low_two_delta=ferr)
        (OUT/'ibp_vv.json').write_text(json.dumps({'dps':mp.mp.dps,'ordering':['eps^-4','eps^-3','eps^-2','eps^-1'],
                 'local_checks':local,'points':rows},default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
