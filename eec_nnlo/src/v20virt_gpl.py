"""Weight-five all-angle soft + collinear compensation for the R4 regulator.
This is a debit in H4, separate from the already matched H3.
"""
from functools import lru_cache
import gzip,json,sys
from flint import arb,ctx
import numpy as np
import sympy as s
from v20virt_ct import F,N,f,G,D,v,Z,V,T,expressions,root,soft_constants
from v20hard import _private
import v20hard_build as build
target=root/'results/v20virt_gpl.json.gz'
labels=('C','S','m1','m2','M2-m3/12')
def polynomials():
    A,B,H=build.A,build.B,build.H
    hF,hA=build.HS[:2]
    q=s.Rational(13,2)-6*Z;g=s.Rational(67,9)-6*Z;p=-s.Rational(23,9)
    one=F*(hF+H**2+Z)+N*(hA+(A**2+B**2-H**2+Z)/2)
    wg=one+2*(F*q+N*g+f*p)
    wd=one+4*F*q
    cols=(F**2,F*N,N**2,F*f,N*f,f**2)
    z=expressions()
    C=z['q'].subs(v,(2*F-N)*H+N*A)+z['q'].subs(v,(2*F-N)*H+N*B)
    C+=(z['g']+z['p']).subs(v,N*(A+B))
    C=C.subs({D:wd,G:wg})
    S=w1=w2=w3=0
    for col,L,U in ((2*F-N,H,A-B),(N,A,H-B),(N,B,H-A)):
        S+=col*(L**2*(wg+3*N*Z)/2-N*L**4/24)
        w1+=col*(wg+3*N*Z+N*(U**2-L**2)/4)
        w2-=col*N*L/4
        w3+=col*N
    def poly(x):
        t=s.Poly(s.expand(x).subs(Z**2,5*T/2),F,N,f)
        return [s.Poly(t.coeff_monomial(c),*build.SYMBOLS,domain=s.QQ)for c in cols]
    return [poly(x)for x in (C,S,w1,w2,w3)]
def make():
    hs=build.hard_series()
    op=build.op;reduce=build.reduce
    pieces=[]
    for row in polynomials():
        zero=[s.Poly(0,*build.SYMBOLS,domain=s.QQ)]*6
        pieces.append(build.project(build.expand([zero]*4+[row],hs)[4]))
    basis,index=build.basis_for({(i,ch):r for i,part in enumerate(pieces)for ch,r in part.items()})
    rows=[];co={}
    for i,part in enumerate(pieces):
        for ch,terms in part.items():
            if not terms:continue
            rec=reduce.records(reduce.summarize_terms(terms,index,basis['edges']),co)
            rows.append(['operator',i-4,ch,rec])
    raw=build.vv.archive()
    obj=dict(scope='Debit from raw R4^a integral; indices encode C, S, m1, m2, M2-m3/12, not Laurent powers.',
        factors=labels,colors=op.COLS,bases={'operator':basis},rows=rows,ratios=raw['ratios'],coefficients=list(co))
    target.write_bytes(gzip.compress(json.dumps(obj,separators=(',',':'),default=int).encode(),mtime=0))
    print(len(rows),len(co),target.stat().st_size,flush=True)
@lru_cache(None)
def archive():
    d=json.loads(gzip.decompress(target.read_bytes()).decode())
    assert tuple(d['factors'])==labels
    # Empty remainder channels for the shared add-up routine.
    for ch in list('ABCDEFS')+['ggg']:
        kind='ggg' if ch=='ggg' else 'qqg012'
        d['bases'][kind]=dict(basis=[],edges=[])
        d['rows'].append([kind,0,ch,[]])
    return d
engine=_private('v20vv')
engine.archive=archive
def constants(n):
    from math import factorial
    one=arb(1);u=arb(3)/4
    def a(j,t,h=1):
        if t==h:return (-1)**j*factorial(j)*arb(j+1).zeta()
        return sum((-1)**k*(factorial(j)//factorial(j-k))*t.log()**(j-k)*(t/h).polylog(k+1)
                    for k in range(j+1)if t!=h or j==k)
    m=[a(j,one)-2*a(j,one,2)+(-u.log())**(j+1)/(j+1)+(-1)**j*(a(j,one)-a(j,u))+a(j,one/u,2)
       for j in (1,2,3)]
    t=w=arb(0)
    for k in range(1,n+1):
        t+=w*arb((1,-2*k))/k**2
        w+=one/k**2
    t+=arb(0,arb((1,-2*n)))
    M=(arb(2).zeta()*(one/4).polylog(2)-7*arb(4).zeta()/4-t)/4
    return m[0],m[1],M-m[2]/12
def enclose(z,digits=15):
    for extra in (6,20,40):
        r=engine.enclose(z,digits+extra,True)
        with ctx.workdps(r['workdigits']):
            C,S,m1,m2,w=r['operator'][:,:6]
            a,b,c=constants(r['order'])
            S=S+m1*a+m2*b+w*c
            if all(y.rad()<arb(10)**(-digits) for y in (*S,*C)):
                return np.stack([S,C])
    raise ArithmeticError('target absolute radius not reached')
def evaluate(z,digits=15):
    t=enclose(z,digits)
    return np.array([[float(x.mid()) for x in row]for row in t])
def verify():
    from v20virt_grid import ct
    checks=[]
    for z in ('.25','.5','.75'):
        out=enclose(z,16)
        y=np.array([[float(x.mid()) for x in row]for row in out])
        grid=ct(float(z),192,60)
        err=float(np.max(abs(y-grid)/(1+abs(y))))
        print(z,err,y,flush=True)
        assert err<1e-5
        checks.append(dict(z=z,absolute_radius_bound='1e-16',soft=[x.str(21)for x in out[0]],
                    collinear=[x.str(21)for x in out[1]],grid_scaled=err))
    (root/'results/v20virt_gpl.json').write_text(json.dumps(dict(colors=build.op.COLS,
        scope='Subtract both rows from regulated raw four-parton Measured FP at each z. No change to H3.',
        checks=checks),indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    if '--verify-only' not in sys.argv:make()
    verify()
