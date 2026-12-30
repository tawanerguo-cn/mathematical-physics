"""Read the actual exact channel solutions and extract the LP by series."""
from pathlib import Path
from functools import lru_cache
import sympy as s
import endpoints as ep
import json
ROOT=Path(__file__).resolve().parents[1]
L,z,x=s.symbols('L z x')
Z=s.zeta(2)
@lru_cache(None)
def taylor(word):
    # polynomial in x=1/p, at x=0. No trailing zeros.
    if not word:return [s.S.One]+[s.S.Zero]*24
    a=word[0]; tail=taylor(word[1:])
    if a==0:
        assert tail[0]==0
        return [s.S.Zero]+[tail[k]/k for k in range(1,25)]
    seq=[s.S.Zero]
    for k in range(24):seq.append((k*seq[-1]-tail[k])/((k+1)*a))
    return seq
def powers(nd):
    # rational functions of p=1/x, Laurent about either endpoint
    num,den=({k:s.Rational(h,j) for k,h,j in row} for row in nd)
    degree=max(num)-max(den)
    assert degree<=20
    a=min(num)-min(den)
    assert a>=-2
    back=-num[min(num)]/den[min(den)] if a==-2 else 0
    coeffs={}
    for i in range(degree+1):
        r=num.get(max(num)-i,0)
        for k in range(1,i+1):r-=den.get(max(den)-k,0)*coeffs[k-i+degree]
        coeffs[degree-i]=r/den[max(den)]
    return back,coeffs

def mixed():
    rows=json.loads((ROOT/'results/ps_hpl.json').read_text())
    vals=[]
    for n in (0,1,2):
        leading={};series={}
        for word,l,h,k,nd in rows[n]:
            word=tuple(word)
            c,poly=powers(nd)
            b=Z**h*s.zeta(3)**k
            if c and l==0:leading[word]=leading.get(word,0)+c*b
            seq=taylor(word)
            for d,v in poly.items():
                for j in range(d+1):
                    series[j-d]=series.get(j-d,0)+L**l*b*v*seq[j]
        series={k:s.expand(v) for k,v in series.items() if s.expand(v)!=0}
        assert set(series)<={-2,0},series
        # x^-2 = p^2 = 1 - 1/z
        lo=-series[-2]
        const=series[-2]+series.get(0,0)
        assert leading.get((-1,),0)==leading.get((1,),0)
        assert leading.get((0,1),0)==leading.get((0,-1),0)
        assert all(leading.get((i,j),0)==leading.get((1,1),0) for i in (1,-1) for j in (1,-1))
        assert set(leading)<={(),(-1,),(1,),(-1,-1),(-1,1),(1,-1),(1,1),(0,1),(0,-1)}
        hi=(leading[()]-leading.get((1,),0)*L+leading.get((1,1),0)*L**2/2+
             leading.get((0,1),0)*(Z/2+L**2/4))
        vals.append((lo,const,hi))
    return [s.expand(s.Rational(8,9)*(t-Z*r)) for t,r in zip(vals[2],vals[0])]

def secondary():
    h=s.harmonic
    def li(x,k):
        return sum(x**n/n**k for n in range(1,17))
    def N(x):return sum(x**n*h(n-1)/n**2 for n in range(1,17))
    a=-li(x**2,1); b=li(x**2,2); delta=li(x,2)-li(-x,2)
    j=(li(x,1)-li(-x,1))/2
    T=[1,a/2-L,L*L-L*a-2*Z]
    J=[j,delta-L*j,L*L*j-2*L*delta+4*(li(x,3)-li(-x,3)-N(x)+N(-x))-2*(Z-b)*j]
    K=[-a/2,b+L*a/2,-L*L*a/2-2*L*b+4*li(x**2,3)+(Z-b)*a-2*N(x**2)]
    val=0
    for i,row in enumerate(json.loads((ROOT/'data/nlo_ss_coeffs.json').read_text())['C']):
        f,g,h0=[s.Poly(c,z).as_expr().subs(z,x**2)/(d*x**(2*n)) for c,d,n in row[:3]]
        val+=f*T[i]+g*J[i]/x+h0*K[i]/x**2
    p=s.Poly(s.cancel(val*x**8),x)
    assert all(p.nth(k)==0 for k in range(6))
    return [p.nth(6),p.nth(8),s.S.Zero]

def primary():
    d=json.loads((ROOT/'results/ibp_pp.json').read_text())['C_pp']
    rules=dict(lt=L,lz=s.S.Zero,zeta2=Z,zeta3=s.zeta(3),L2z=Z,L3z=s.zeta(3),L3t=s.S.Zero)
    hi=sum(s.sympify(k,locals=rules)*s.cancel((1-z)*s.sympify(v)).subs(z,1) for k,v in d.items())
    D=s.Rational
    # Taylor s.t. T=Li3(1-z) via dT/dz=-(zeta2-Li2(z)-ln(z)ln(1-z))/(1-z)
    rules['lz']=L;rules['lt']=-sum(z**k/k for k in range(1,8))
    for k in (2,3):rules[f'L{k}z']=sum(z**i/i**k for i in range(1,8))
    rules['L3t']=s.zeta(3)-sum(z**k*((Z-s.harmonic(k-1,2))/k+s.harmonic(k-1)*(L-1/s.Integer(k))/k) for k in range(1,8))
    f=sum(s.sympify(k,locals=rules)*s.sympify(v) for k,v in d.items())
    q=s.Poly(s.cancel(f*z**5*(1-z)),z)
    assert all(q.nth(j)==0 for j in range(5))
    return [s.S.Zero,q.nth(5),s.expand(hi)]
def main():
    pairs={'PP':primary(),'SS':secondary(),'PS':mixed()}
    tot=[s.expand(sum(e)) for e in zip(*pairs.values())]
    def conv(l):
        return s.expand(sum(t.coeff(ep.CF).coeff(ep.F,2)*L**j for j,t in enumerate(l)))
    assert s.expand(tot[0]-conv(ep.small()))==0
    assert s.expand(tot[2]-conv(ep.back()))==0
    pairs['sum']=tot
    report={k:dict(zip(('z0_LP','z0_NLP','z1_LP'),map(str,v))) for k,v in pairs.items()}
    print(json.dumps(report,indent=2))
    (ROOT/'results/nf2_limits.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':main()
