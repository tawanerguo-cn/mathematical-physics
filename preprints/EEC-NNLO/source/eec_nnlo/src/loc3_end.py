"""Exact open-angle endpoints using a connection matrix at infinity."""
from loc3 import WORDS,TABLE,ROOT
from loc3_generate import shuffle
from moments_euler import generate
import sympy as s
from functools import lru_cache as cache
from itertools import product
from collections import defaultdict
import json,nlo
I,P,L=s.I,s.pi,s.Symbol('L')
@cache(None)
def admissible():
    known={(-1,):s.log(2)}
    for k in range(2,5):generate(k,known)
    assert not any(v.free_symbols for v in known.values())
    return known
@cache(None)
def U(w):
    if not w:return s.Integer(1)
    if w[0]==1:a,b=(1,),w[1:]
    elif w[-1]==0:a,b=(0,),w[:-1]
    else:return admissible()[w]
    d=shuffle(a,b)
    return -sum(c*U(v) for v,c in d.items() if v!=w)/s.Integer(d[w])

@cache(None)
def pull(w):
    return [(v,(-1)**v.count(0)) for v in product(*[((0,a) if a else (0,)) for a in w])]
@cache(None)
def Urev(w):
    return (-1)**len(w)*sum(c*U(v[::-1]) for v,c in pull(w))

def chen(f,g):
    @cache(None)
    def h(w):
        return s.expand(sum(f(w[:i])*g(w[i:]) for i in range(len(w)+1)))
    return h
def rot(a,c):
    return lambda w: (I*P*c)**len(w)/s.factorial(len(w)) if a is None or all(k==a for k in w) else s.S.Zero

connection=chen(rot(None,s.Rational(1,2)),chen(Urev,chen(rot(1,-1),chen(U,rot(0,-s.Rational(1,2))))))

def check():
    from loc3 import _direct as gpls,mp
    mp.dps=40
    a=gpls(mp.mpf('1.2'))
    b=gpls(1/mp.mpf('1.2'))
    err=0
    for w in WORDS:
        value=0
        for j in range(len(w)+1):
            r,t=connection(w[j:]).as_real_imag()
            C=mp.mpc(str(s.N(r,45)),str(s.N(t,45)))
            value+=C*sum(c*b[v].conjugate() for v,c in pull(w[:j]))
        err=max(err,abs(a[w]-value))
    print('connection error',err)
    assert err<mp.mpf('1e-37')

@cache(None)
def coeff(w,n,j,side):
    """Coefficient x^n log^j x for side 0, or u^n log^j u, u=1/x, side 1."""
    if n<0 or j>len(w):return s.S.Zero
    if not w:return s.Integer(n==0 and j==0)
    if n==0:
        if not j:return connection(w) if side else s.S.Zero
        sign=-1 if side else int(w[0]==0)
        return sign*coeff(w[1:],0,j-1,side)/j
    if side:
        rhs=-sum((-I*w[0])**k*coeff(w[1:],n-k,j,side) for k in range(n+1))
    elif not w[0]:
        rhs=coeff(w[1:],n,j,side)
    else:
        rhs=-sum((I*w[0])**k*coeff(w[1:],n-k,j,side) for k in range(1,n+1))
    return s.expand((rhs-(j+1)*coeff(w,n,j+1,side))/n)

@cache(None)
def change(p,j,h):
    # [d^h] (1-d)^(-p/2) ((L-log(1-d))/2)^j
    if not j:return (-1)**h*s.binomial(-s.Rational(p,2),h)
    return (L*change(p,j-1,h)+sum(change(p,j-1,h-m)/m for m in range(1,h+1)))/2

def project(table,side,order):
    src=defaultdict(lambda:s.S.Zero)
    top=2*order
    for w,i,t,(r,r1,r2),l,b in table:
        assert r1==r2==0
        for m,a in enumerate(b):
            if not a:continue
            p=(m-r)*(-1 if side else 1)
            fac=I**(m-r)*s.Rational(a,l)*P**(2*i)*s.zeta(3)**t
            for n in range(0,top-p+1):
                for j in range(0,len(w)+1):
                    v=coeff(tuple(w),n,j,side)
                    if v:src[n+p,j]+=fac*v
    out=defaultdict(lambda:s.S.Zero)
    for (p,j),u in src.items():
        u=s.expand(u)
        if not u:continue
        assert p>=-2 and not u.has(I),(p,j,u)
        for h in range((top-p)//2+1):out[p+2*h]+=u*change(p,j,h)
    return {k:s.expand(v) for k,v in sorted(out.items()) if v}

def endpoint(side,order=2):
    assert side in (0,1) and -1<=order<=4-side
    d={k:project(table,side,order) for k,table in TABLE.items()}
    def nlo_row(k,r):
        return 2*sum(L**j*s.zeta(2)**m*s.zeta(3)**n*s.log(2)**h*s.Rational(p,q)
                    for i,j,m,n,h,p,q in nlo.TABLE[k][str(side)] if 2*i==r)
    for r in range(-2,2*order+1):
        def v(k):
            return d[k].get(r,s.S.Zero)
        def setval(k,u):
            q=s.expand(u)
            if q:d.setdefault(k,{})[r]=q
        bff=nlo_row('Blc',r)-2*nlo_row('Bnlc',r)+2*nlo_row('Bqq',r)
        setval('F0',2*(bff-v('H0'))-3*v('A'))
        setval('catani',v('E20')+v('E11'))
        setval('D3',v('catani')+v('extra'))
        setval('local_match',v('D3')-10*v('F0')/9)
        setval('soft_mass_0',v('logS2')-3*v('logS')+(5-P**2/3)*v('A')+v('F0'))
        setval('soft_mass_1',3*v('A')-2*v('logS'))
        setval('soft_mass_2',v('A'))
    return d
def run():
    data={}
    for side in range(2):
        d=endpoint(side,3)
        data[side]=d
        print('side',side)
        for k,v in d.items():print(k,list(v),s.collect(v[-2],L),flush=True)
    (ROOT/'results/loc3_end.json').write_text(json.dumps(data,default=str,indent=2)+'\n')
if __name__=='__main__':run()
