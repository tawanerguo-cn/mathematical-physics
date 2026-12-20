"""Unsubtracted UV-renormalized three-body NS double virtual finite coefficient in CDR.
Finite Catani remainders use amplitude_qqg's DE, not the EERAD3 integrated subtraction.
"""
from __future__ import annotations
import functools
import json
import time
import mpmath as mp
import sympy as s
from ibp_vv import F,C,f,OUT,colors,logz,ell,p,zeta3,hard,box
from ibp_insertions import beta,K
from ibp_three import tree_epsilon

@functools.lru_cache(1)
def generator(symbolic=False):
    ly,lz,lw=s.symbols('ly lz lw')
    T=s.symbols('T0:5')
    HF=s.symbols('h0:3')
    HC=s.symbols('g0:3')
    H=[F*x+C*y for x,y in zip(HF,HC)]
    L=C*(ly+lz)+(2*F-C)*lw
    S=C+2*F
    b=beta/2
    J=L-3*F-b
    def rho(n):
        return C*(ly**n+lz**n)+(2*F-C)*lw**n
    def sigma(n):
        return (3*C/4+b/2)*(ly**n+lz**n)+3*(2*F-C)/2*lw**n
    # Finite and linear terms of 2 Re I^(1), (4.5)
    D0=-rho(2)/2+sigma(1)+7*p*S/12
    D1=rho(3)/6-sigma(2)/2-7*p*J/12+zeta3*S/3
    # Constant term of 2 Re I^(2) after adding Re (I^(1))^2
    X0=b*D1+K*D0+p/4*(b*J/2-K*S/4)-7*zeta3*b*S/12
    q,l=logz(2,1,L)
    z2=s.expand(l)
    B=[S**2/2,-S*J+z2.coeff('eps',-3),J**2/2+z2.coeff('eps',-2),z2.coeff('eps',-1)]
    add=sum(B[i]*T[4-i] for i in range(4))-S*H[2]+J*H[1]+D0*H[0]+(X0-D0**2/2)*T[0]
    poly=s.Poly(F*add,F,C,f)
    coeffs=[poly.coeff_monomial(c) for c in colors]
    # nf^2 bare three-body contribution is exclusively from coupling renormalization.
    catani_f2=2*T[0]*((-17*p-20*(ly+lz)+3*ly*lz+15*(ly**2+lz**2)/2)/108+
                       (2*p+ly*lz+(ly**2+lz**2)/2)/36)
    assert s.expand(coeffs[-1]+catani_f2-4*T[2]/9)==0
    if symbolic:return coeffs[3],q,l,ly,lz,lw,T,HF
    return s.lambdify((p,zeta3,ly,lz,lw)+T+HF+HC,coeffs,'mpmath',cse=True)

def density(y,z,w):
    h,g=hard(y,z,w,check=False,second=True)
    ly,lz,lw=map(mp.log,(y,z,w))
    a=-ly-lz-lw
    p=mp.pi**2
    u=mp.zeta(3)
    M=[1,a,a*a/2-p/12,a**3/6-p*a/12-u/3,a**4/24-p*a*a/24-u*a/3+p*p/1440]
    F0=y/z+z/y+2*w/(y*z)
    F1=-y/z-z/y-2
    def times(m):
        return tuple(sum(x*M[i-j] for j,x in enumerate(m[:i+1])) for i in range(3))
    T=(F0,)+tuple(F0*M[i]+F1*M[i-1] for i in range(1,5))
    return generator()(p,u,ly,lz,lw,*T,*times(h),*times(g))

def angular_addition(z,invstep=16,T=4):
    z=mp.mpf(z)
    if not 0<z<1: raise ValueError('requires 0<z<1')
    result=[mp.mpf(0)]*6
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
        for x,d,m in ((a,b,1),(b,a,2)):
            for j,h in enumerate(density(x,tm,d)):
                result[j]+=m*fac*h
    return result

def remainders(z,nmax=82):
    from amplitude_qqg import stripped
    def transform(A,B,C,D,E,F):
        return (8*C,-4*B-8*C,2*(A+B+C),-8*E,4*(D+E),8*F)
    tmp=[]
    for suffix in ('20','11'):
        x=transform(*(mp.mpf(str(stripped(str(z),nmax=nmax,channel=ch+suffix))) for ch in 'ABCDEF'))
        tmp.append(x)
    return tuple(a+b for a,b in zip(*tmp))

def box2_direct(y,z,w):
    # Same parameter map as ibp_vv.box_direct to one more order.
    # -Gamma(1+e)e^(gamma e)cos(pi e) * (1-2e)B(1-e,1-e)
    # has normalized second coefficient -7 pi^2/12.
    def kernel(t):
        a,b=t*y,z+(1-z)*t
        return ((mp.log(b)**3-mp.log(a)**3)/6-7*mp.pi**2*mp.log(b/a)/12)/(b-a)
    return -mp.quad(kernel,[0,mp.mpf('.25'),1])

def main():
    mp.mp.dps=36
    y,z,w=map(mp.mpf,('0.2','0.35','0.45'))
    boxdev=abs(box(y,z,w,True)[2]-box2_direct(y,z,w))
    assert boxdev<mp.mpf('1e-28')
    print('boxdev',boxdev,flush=True)
    rows={}
    for x in ('0.5','0.01','0.05','0.1','0.25','0.75','0.9','0.95','0.99'):
        start=time.perf_counter()
        step=18 if mp.mpf(x)>=mp.mpf('.9') else 12
        vals=angular_addition(x,step+4)
        alternate=angular_addition(x,step)
        r=remainders(x,86)
        rtest=remainders(x,64)
        err0=max(abs(a-b) for a,b in zip(vals,alternate))
        err1=max(abs(a-b) for a,b in zip(r,rtest))
        total=[a+b for a,b in zip(vals,r)]
        target=4*tree_epsilon(x,2)[2]/9
        err=abs(total[-1]-target)
        print(x,mp.nstr(err,8),mp.nstr(total,10),round(time.perf_counter()-start,2),flush=True)
        assert err<mp.mpf('1e-8')*(1+abs(target))
        rows[x]=dict(invsteps=[step+4,step],operator_grid_delta=err0,DE_86_vs_64_delta=err1,catani_finite=r,operator_addition=vals,total=total,nf2_expected=target,nf2_delta=err)
        (OUT/'ibp_raw.json').write_text(json.dumps({'dps_operator':mp.mp.dps,'DE':'longdouble, nmax=86',
                'ordering':list(map(str,colors)),'box2dev':boxdev,'points':rows},default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
