"""Weight-four PP boundary and smooth(z,2,e) through order three."""
from __future__ import annotations
from functools import lru_cache
from pathlib import Path
import json
import sympy as s
import mpmath as mp
from v4f_hpl import H,z,t,e,Z2,Z3
OUT=Path(__file__).resolve().parents[1]/'results'/'v4f_weight4.json'
n=s.Symbol('n')
Z4=s.Symbol('Z4')
MZV={(2,):Z2,(3,):Z3,(4,):Z4,(2,1):Z3,(3,1):Z4/4,(2,2):3*Z4/4,(2,1,1):Z4}
@lru_cache(None)
def harmonic(j,w):
    if not w:return s.Integer(1)
    return sum(harmonic(a-1,w[1:])/s.Integer(a)**w[0] for a in range(1,j+1))
@lru_cache(None)
def sum_partial(j,p,w):
    # common divergent S_N(1,w) is omitted, its total coefficient is identically zero
    v=MZV[p,*w] if p>1 else 0
    v-=harmonic(j,(p,)+w)
    if w:
        for l in range(1,j+1):
            q=1/((n+l)**p*n**w[0])
            v-=euler_sum(q,w[1:])
            v+=sum(q.subs(n,u)*harmonic(u-1,w[1:]) for u in range(1,j-l+1))
    return s.expand(v)
@lru_cache(None)
def euler_sum(q,w):
    v=0
    div=0
    for term in s.Add.make_args(s.apart(q,n)):
        coef,den=term.as_independent(n,as_Add=False)
        a,b=den.as_base_exp()
        j,p=int(a.subs(n,0)),int(-b)
        assert p>0 and j>=0 and a==n+j
        v+=coef*sum_partial(j,p,w)
        if p==1:div+=coef
    assert div==0
    return s.expand(v)
def seed_terms(k=2):
    r=k+2
    R=36/(n*(n+3)**2*(n+4))
    def L(p):
        return sum(c*(sum(1/(n+i)**p for i in range(j+1))-s.harmonic(j,p))
                   for c,j in [(-2,2),(1,3),(2**p,4)])
    a=euler_sum(R,())
    b=2*euler_sum(R,(1,))+r*euler_sum(R*L(1),())
    c=(8*euler_sum(R,(1,1))+(4+3*r*r-k*k)*euler_sum(R,(2,))+4*r*euler_sum(R*L(1),(1,))
         +r*r*euler_sum(R*(L(1)**2+L(2)),()))/2
    return [s.Integer(1),-k*a,s.expand(-k*b),s.expand(-k*c)]
def generate():
    from v4f_hpl import row
    seed=seed_terms()
    obj={'series':'smooth(z,2,e) = exp(-e*(log z + 3 log(1-z))) sum_j e^j rows[j]',
         'key':'word,i,j,k for H_word(z)*zeta(2)^i*zeta(3)^j*zeta(4)^k, H1=-log(1-z)',
         'seed_3F2':[str(x) for x in seed],
         'rows':row(2,order=3,seedinput=seed)}
    OUT.write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':generate()

@lru_cache(1)
def table():
    return [[(*key.split(','),s.lambdify(z,s.sympify(val),'mpmath'))
                for key,val in row.items()] for row in json.loads(OUT.read_text())['rows']]
def hpl(x):
    words=sorted({w[j:] for row in table() for w,*_ in row for j in range(len(w)+1)},key=len)
    f={w:mp.mpf(int(not w)) for w in words}
    start=mp.mpf(0)
    n=int(mp.ceil((mp.mp.dps+10)*mp.log(10,2)))
    while start<x:
        h=min((1-start)/2,x-start)
        tmp={'':[mp.mpf(1)]+[mp.mpf(0)]*n}
        for w in words[1:]:
            y=tmp[w[1:]]
            if start==0 and w[0]=='0':
                assert not y[0]
                tmp[w]=[f[w]]+[y[k]/k for k in range(1,n+1)]
            else:
                a=h/(1-start if w[0]=='1' else start)
                b=a if w[0]=='1' else -a
                accum=mp.mpf(0)
                arr=[f[w]]
                for k in range(1,n+1):
                    accum=a*y[k-1]+b*accum
                    arr.append(accum/k)
                tmp[w]=arr
        f={w:mp.fsum(arr) for w,arr in tmp.items()}
        if h==x-start:break
        start+=h
    return f
def smooth_coefficients(z):
    """Returns (-2 eps)*I_2,PP through epsilon^3, not divided by -2 eps."""
    with mp.extradps((len(z) if isinstance(z,str) else 0)+10):
        x=mp.mpf(z)
        if not 0<x<1:raise ValueError('0<z<1')
        with mp.extradps(10+int(-7*mp.log10(x)-2*mp.log10(1-x))):
            f=hpl(x)
            a,b,c=mp.zeta(2),mp.zeta(3),mp.zeta(4)
            vals=[mp.fsum(f[w]*a**int(i)*b**int(j)*c**int(k)*v(x) for w,i,j,k,v in row) for row in table()]
            L=-mp.log(x)-3*mp.log1p(-x)
            result=[mp.fsum(vals[j]*L**(k-j)/mp.factorial(k-j) for j in range(k+1)) for k in range(4)]
    return tuple(+u for u in result)
