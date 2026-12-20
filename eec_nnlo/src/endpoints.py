"""Exact leading-power EEC endpoint data.  a=alpha_s/(2 pi), Born normalization.
F=T_F n_f; S=(sum charges)^2/(sum charges^2) * d_abc^2/Nc.
The timelike matrix and matching inputs come from DMZ 1905.01310v1.
Resummation coefficients are from AF 2403.04077v2, cf. EMV 2012.07859v2.
Only e+e- annihilation is implemented.
"""
from functools import lru_cache
from pathlib import Path
import json
from sympy import (symbols, Rational as R, zeta, Matrix, zeros, factorial, binomial,
                   expand, sympify, Integer, Poly, pi)
CF, CA, F, S = symbols('CF CA F S')
z2,z3,z4,z5,z6 = map(zeta,range(2,7))
DATA = Path(__file__).resolve().parents[1]/'data'
def _read(expr):
    return sympify(expr, locals={'CF':CF,'CA':CA,'F':F,'S':S,'zeta':zeta,'pi':pi})
def _check(n):
    if n not in (0,1,2,3): raise NotImplementedError(f"Order {n} unavailable")

@lru_cache(None)
def _small_all():
    x = symbols("L") # L = log(z Q^2 / mu^2)
    inputs = json.loads((DATA/'endpoints_dmz.json').read_text())
    p={k:_read(v) for k,v in inputs.items()}
    jets=[Matrix([[1,1]])]
    c=[[]]
    delta=[R(1,2)]
    for n in range(1,4):
        # At three loops only the quark column of gamma^(2) is needed.
        cols = 'q' if n==3 else 'qg'
        slope = zeros(1,len(cols))
        for m in range(n):
            order=n-1-m
            for k in range(m+1):
                gamma=Matrix([[p["d"*k+"gT"+i+j+str(order)] for j in cols] for i in 'qg'])
                slope += (2**k/factorial(k))*jets[m].diff(x,k)*gamma
            if m:
                slope -= m*p[f'b_{order}']*jets[m][:,:len(cols)]
        if n<=2:
            boundary=Matrix([[p[f'J_{i}_{n}'] for i in cols]])
            jets.append(boundary+slope.applyfunc(lambda t:Poly(t,x).integrate().as_expr()))
        # z d/dz projects off the unknown 3-loop constant, never set to zero.
        dSigma = slope[0,0]/2
        for h in range(1,n):
            m=n-h
            for k in range(m):
                H=Matrix([p['d'*k+'hee'+i+str(h)] for i in 'qg'])
                dSigma += 2**k/factorial(k)*(jets[m].diff(x,k+1)*H)[0]
        dSigma=expand(dSigma/2**n)
        c.append([dSigma.coeff(x,k) for k in range(n)])
        if n<=2:
            value=jets[n][0,0].subs(x,0)/2
            for h in range(1,n+1):
                m=n-h
                for k in range(m+1):
                    H=Matrix([p['d'*k+'hee'+i+str(h)] for i in 'qg'])
                    value += 2**k/factorial(k)*(jets[m].diff(x,k).subs(x,0)*H)[0]
            delta.append(expand(value/2**n))
    return c,delta

def small(n=3):
    """Ascending powers of log(z) multiplying [1/z] at order a^n."""
    _check(n)
    return _small_all()[0][n][:]

def v0(n):
    """delta(z) contact. Third order requires further matching."""
    _check(n)
    if n==3: raise NotImplementedError("V0(3) requires the integrated regular part or three-loop matching")
    return _small_all()[1][n]

@lru_cache(None)
def total(n):
    """R_n, total/Born rate. EMV 2012.07859v2 appendix C."""
    _check(n)
    f=2*F
    if n==0: return Integer(1)
    if n==1: return 3*CF/2
    if n==2: return expand((-3*CF**2/2 + CA*CF*(R(123,2)-44*z3) - CF*f*(11-8*z3))/4)
    return expand((
        -69*CF**3/2 - CA*CF**2*(127+572*z3-880*z5)
        + CA**2*CF*(R(90445,54)-242*z2/3-10948*z3/9-440*z5/3)
        - CF**2*f*(R(29,2)-152*z3+160*z5)
        - CA*CF*f*(R(15520,27)-88*z2/3-3584*z3/9-80*z5/3)
        + CF*f**2*(R(1208,27)-8*z2/3-304*z3/9)
        + S*(R(176,3)-128*z3)/16)/8)

def af_coeffs():
    """AF Sec. 4 constants, expanded in u=alpha_s/pi and normalized by total."""
    f=2*F
    A=[0,CF,
       CF*(CA*(R(67,36)-z2/2)-5*f/18),
       CF*(CA**2*(R(15503,2592)-67*z2/36+11*z4/8-11*z3/4)
           +CA*f*(-R(2051,1296)+5*z2/18)+CF*f*(-R(55,96)+z3/2)+25*f**2/324)]
    B=[0,-3*CF/2,
       CF*(CA*(-R(35,16)+11*z2/4+3*z3/2)+CF*(-R(3,16)+3*z2/2-3*z3)
           +f*(R(3,8)-z2/2)),
       CF*(CA*f*(-377*z2/72-7*z3/12+7*z4/12+R(707,432))
           +CA*CF*(-z2*z3/2+161*z2/48+49*z3/6-413*z4/48-15*z5/4-R(97,144))
           +CA**2*(1105*z2/72+17*z3/12-163*z4/48-5*z5/4-R(4241,864))
           +CF*f*(-2*z2/3-5*z3/3+31*z4/24+R(505,576))
           +f**2*(7*z2/18+z3/6-R(49,432))
           +CF**2*(z2*z3-9*z2/16-17*z3/8-9*z4/2+15*z5/2-R(29,64)))]
    H=[Integer(1), -CF*(R(11,4)+z2),
       CF*(CA*(-R(2635,288)-13*z2/9-z4+82*z3/9)
           +CF*(R(371,96)+55*z2/8+6*z4-13*z3)+f*(R(215,144)+z2/9-z3/9)),
       CF*(CA**2*(-437*z2*z3/72-701*z2/2592-7*z3**2/4+157393*z3/2592+3815*z4/576-625*z5/24+59*z6/32-R(493351,10368))
           +CA*f*(73*z2*z3/36-2257*z2/1296-6113*z3/648-145*z4/144+25*z5/12+R(19453,1296))
           +CA*CF*(-127*z2*z3/36+1601*z2/48+5*z3**2-4103*z3/48+299*z4/36+121*z5/12+11*z6/16+R(26945,864))
           +CF**2*(22*z2*z3-1553*z2/96-14*z3**2/3+1111*z3/48-385*z4/8+125*z5/3-21*z6-R(2353,384))
           +CF*f*(-55*z2*z3/18-1207*z2/288+809*z3/72+29*z4/144-8*z5/3-R(10213,3456))
           +f**2*(181*z2/648-25*z3/324-z4/18-R(715,648)))
       +S*(19*z3/96-5*z5/12+R(1,192)+5*z2/32-z4/64)]
    return A,B,H

@lru_cache(None)
def _back_all():
    L=symbols('L')
    A,B,H=af_coeffs()
    b0=(11*CA-4*F)/12
    b1=(17*CA**2-10*CA*F-6*CF*F)/24
    K=[A[i]*L+B[i] for i in range(4)]
    expo=[0, -K[1], -K[2]-b0*L*K[1],
          -K[3]-2*b0*L*K[2]-(b0**2*L**2+b1*L)*K[1]]
    sud=[Integer(1)]
    for n in range(1,4):
        expo[n]=Poly(expo[n],L).integrate().as_expr()
        sud.append(sum(i*expo[i]*sud[n-i] for i in range(1,n+1))/n)
    # M[j] = jth derivative of e^(2 gamma eta) Gamma(1+eta)/Gamma(1-eta).
    M=[1,0,0,-4*z3,0,-48*z5,160*z3**2]
    d,delta=[],[]
    for n in range(4):
        w=expand(sum(total(i)*2**(n-i)*H[j]*sud[n-i-j] for i in range(n+1) for j in range(n-i+1))/2)
        delta.append(expand(sum(w.coeff(L,j)*M[j] for j in range(2*n+1))))
        d.append([expand((-1)**(k+1)*sum(
            w.coeff(L,j)*j*binomial(j-1,k)*M[j-k-1] for j in range(k+1,2*n+1)))
                  for k in range(2*n)])
    return d,delta

def back(n=3):
    """Ascending powers of log(1-z) multiplying [1/(1-z)] at order a^n."""
    _check(n)
    return _back_all()[0][n][:]

def v1(n=3):
    """delta(1-z) contact at order a^n, including charge factor S."""
    _check(n)
    return _back_all()[1][n]

def m2(n=3):
    """Regular differential coefficient weighted with z after global plus subtraction."""
    _check(n)
    def term(seq):
        return sum((-1)**k*factorial(k)*x for k,x in enumerate(seq))
    return expand(total(n)/2-v1(n)-term(small(n))+term(back(n)))

def coefficients(n=3, *, scale_log=0, normalized_total=False):
    """Full LP coefficients for general L_R=log(mu^2/Q^2). No third-order forward delta."""
    _check(n)
    L=sympify(scale_log)
    b0=(11*CA-4*F)/3
    b1=34*CA**2/3-20*CA*F/3-4*CF*F
    # a(Q) = a(mu) + u a(mu)^2 + v a(mu)^3
    u=b0*L/2
    v=b0**2*L**2/4+b1*L/4
    shift=[[1],[0,1],[0,u,1],[0,v,2*u,1]][n]
    r=[total(i) for i in range(4)]
    denom=[1,-r[1],r[1]**2-r[2],-r[1]**3+2*r[1]*r[2]-r[3]] if normalized_total else [1,0,0,0]
    weights=[sum(shift[h]*denom[h-j] for h in range(j,n+1)) for j in range(n+1)]
    def tower(f):
        seq = [f(j) for j in range(n+1)]
        return [expand(sum(w*p[k] for w,p in zip(weights,seq) if len(p)>k)) for k in range(len(seq[-1]))]
    def scalar(f):
        return expand(sum(w*f(j) for j,w in enumerate(weights)))
    return dict(small=tower(small),back=tower(back),v1=scalar(v1),m2=scalar(m2),
        v0=None if n==3 else scalar(v0),total=scalar(total))

def color_subs(nc,nf,charge_ratio):
    """charge_ratio = (sum e)^2 / sum e^2. Five flavors of EM current give 1/11."""
    N=sympify(nc)
    return {CF:(N**2-1)/(2*N),CA:N,F:sympify(nf)/2,
            S:sympify(charge_ratio)*(N**2-1)*(N**2-4)/N**2}

def lp(distance,side,n=3,*,nc=3,nf=5,dps=40,scale_log=0,normalized_total=False):
    """One leading-power tower divided by distance (z or 1-z), open interval.
    This function deliberately accepts only a single side. Pass exact decimals as strings.
    """
    from sympy import log, N
    x=R(str(distance))
    if not 0<x<1: raise ValueError("distance must lie in (0,1)")
    if side not in ('small','back'): raise ValueError("side must be small or back")
    coeff=coefficients(n,scale_log=scale_log,normalized_total=normalized_total)[side]
    if any(p.has(S) for p in coeff):
        raise NotImplementedError("charge ratio required for singlet terms")
    poly=sum(e*log(x)**k for k,e in enumerate(coeff))
    return N((poly/x).subs(color_subs(nc,nf,0)),dps)

def _serialise():
    import sympy as sy
    from sys import version
    ref=json.loads((DATA/'endpoints_emv.json').read_text())
    nc3=color_subs(3,5,R(1,11))
    allc=[coefficients(n) for n in range(4)]
    monoms=[(0,0,0,0),(1,0,0,0),(2,0,0,0),(1,1,0,0),(1,0,1,0),
            (3,0,0,0),(2,1,0,0),(1,2,0,0),(2,0,1,0),(1,1,1,0),(1,0,2,0),(0,0,0,1)]
    colors=[CF**i*CA**j*F**k*S**l for i,j,k,l in monoms]
    rows={}; comparisons={}; exact={}; numerical={}
    for n,ans in enumerate(allc):
        basis=colors[[0,1,2,5][n]:[1,2,5,12][n]]
        rows[n]={str(b):{} for b in basis}
        exact[n]={}; numerical[n]={}; comparisons[n]={}
        for key,values in ans.items():
            if values is None:
                assert n==3 and key=='v0'
                exact[n][key]=None; numerical[n][key]=None
                for b in basis: rows[n][str(b)][key]=None
                continue
            def mapper(fn,seq):
                return [fn(x) for x in seq] if isinstance(seq,list) else fn(seq)
            def split(x):
                p=Poly(x,CF,CA,F,S)
                assert expand(sum(p.coeff_monomial(b)*b for b in basis)-x)==0
                return p
            exact[n][key]=mapper(str,values)
            numerical[n][key]=mapper(lambda y:str(y.subs(nc3).evalf(35)),values)
            dec=mapper(split,values)
            for b in basis:
                rows[n][str(b)][key]=mapper(lambda y:str(y.coeff_monomial(b)),dec)
            if key in ref:
                expected=ref[key][n]
                if isinstance(values,list):
                    assert len(values)==len(expected)
                    diff=[expand(v-_read(e)) for v,e in zip(values,expected)]
                else:
                    diff=[expand(values-_read(expected))]
                assert all(y==0 for y in diff)
                comparisons[n][key]=[int(y) for y in diff]
    report={
      'scheme':'Born, a=alpha_s/(2*pi), mu=Q. small and back sorted by ascending log power. F=TF*nf, S=(sum e)^2/sum(e^2)*dabc^2/Nc.',
      'status':'Only singular terms and regular Mellin N=2 moments. Null denotes incomplete. No finite-angle C(z).',
      'exact':exact, 'by_color':rows, 'Nc3_nf5_EM':numerical,
      'difference_from_EMV_2012.07859v2':comparisons,
      'version':{'sympy':sy.__version__,'python':version.split()[0]}}
    out=DATA.parent/'results'/'endpoints.json'
    out.write_text(json.dumps(report, indent=2)+'\n')
    print('Exact comparisons:',sum(len(arr) for r in comparisons.values() for arr in r.values()))
    print(json.dumps(numerical[3],indent=2))

if __name__=='__main__':
    _serialise()
