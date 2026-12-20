"""Time-like quark jet, two resolved partons, bare coupling, h=alpha_s/(4*pi).

S coefficients are those of Guan et al. 2408.03019 in alpha_s/pi.
One-loop-squared retains complex conjugation. CDR is recovered before expansion.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
from math import factorial
from itertools import product
import json
import sympy as s
from endpoints import CF,CA,F
from moments_v0 import M
from moments_gpl import shuffle

ROOT=Path(__file__).resolve().parents[1]
T3,T5=s.zeta(3),s.zeta(5)
e=s.Symbol('e')
# keys: powers of e,x,CF,CA,F,pi,zeta3,zeta5 plus GPL word
ONE={(0,0,0,0,0,0,0,0,()):Q(1)}
def amplitudes():
    a=json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf-8'))
    return [[ONE,ONE]]+[[{(*row[:8],tuple(row[8])):Q(row[9]) for row in col}
                          for col in a['LOOP'+str(n)]] for n in (1,2)]

def gluon_one_tree():
    """CDR 2 Re(Sp1 Sp0*) weighted x(1-x), including gg symmetry 1/2."""
    a=json.loads((ROOT/'data/v20end_input.json').read_text(encoding='utf-8'))
    gg,qq=[[{(*t[:8],tuple(t[8])):Q(t[9]) for t in col if t[0]<=2 and t[5]%2==0}
             for col in a[k]] for k in ('GG1','QQ1')]
    assert gg[1]==gg[2] and qq[0]==qq[1]
    x=s.Symbol('x')
    y=1-x
    # At one loop S1-S2=-x*y*S4. Verify as a polynomial coefficient identity.
    check=defaultdict(Q)
    for which,power,sign in ((0,0,1),(1,0,-1),(3,1,1),(3,2,-1)):
        for (l,i,*r),v in gg[which].items():
            check[(l,i+power,*r)]+=v*sign
    assert not any(check.values())
    # The factors below include both the interference and the gg symmetry.
    def weighted(blocks):
        d=defaultdict(Q)
        for col,poly in blocks:
            terms=s.Poly(s.expand(poly),e,x).terms()
            for (l,i,*r),v in col.items():
                for (j,k),val in terms:
                    if l+j<=2:d[(l+j,i+k,*r)]+=v*int(val)
        return integral({k:v for k,v in d.items() if v},2,2)
    D=sum(e**j for j in range(5))
    # First two physical helicities use the same scalar master in g->gg,
    # with the extra component R=S1-S2 restoring the evanescent correction.
    g=weighted([(gg[1],1+x**4+y**4),
                (gg[0],(1-2*e*x*y)*D),(gg[1],-(1-2*e*x*y)*D)])
    q=weighted([(qq[0],2*x*y*(x**2+y**2-e)*D)])
    return s.expand(CA*g/CF),s.expand(F*q/CF)

def product_terms(b,c,hi):
    """Real part of b*c^*, GPL products shuffled before x integration."""
    ret=defaultdict(Q)
    for t,a in b.items():
        for u,d in c.items():
            if (t[5]+u[5])%2 or t[0]+u[0]>hi:continue
            p=tuple(i+j for i,j in zip(t[:-1],u[:-1]))
            for w,m in shuffle(t[-1],u[-1]).items():
                ret[(*p,w)]+=a*d*m
    return ret

def tensor(b,c,hi,scale=1,evanescent=True):
    # Weighted unpolarized CDR bilinear x*[b+ c+^* + x^2 b- c-^*
    #       - e (b+-xb-) (c+-xc-)^*]. Strip 4^n CF.
    d=defaultdict(Q)
    for i,j in product((0,1),repeat=2):
        if i!=j and not evanescent:continue
        for (l,x,*rest),v in product_terms(b[i],c[j],hi-int(i!=j)).items():
            k=(x+1+i+j,*rest)
            if i==j:d[(l,*k)]+=scale*v
            if evanescent and l<hi:d[(l+1,*k)]-=scale*v*(-1)**(i+j)
    return {k:c for k,c in d.items() if c}

@lru_cache(None)
def logmoment(x,w,j):
    # (log x + log(1-x))^j/j! = sum of all binary GPL words of length j
    assert x>=0 and j+len(w)<=5,(x,w,j)
    return s.expand(sum(m*M(x+1,r) for z in product((0,1),repeat=j)
                         for r,m in shuffle(w,z).items()))

@lru_cache(None)
def prefactors(n):
    # e^(gamma_E e)/Gamma(1-e)
    a=[s.S.One]
    for j in range(1,6):a.append(s.expand(-sum(s.zeta(k)*a[j-k] for k in range(2,j+1))/s.Integer(j)))
    return a

def integral(t,n,hi):
    lo=min(k[0] for k in t)
    out=defaultdict(list)
    for (l,x,f,a,r,p,u,v,w),c in t.items():
        color=4**n*CF**(f+1)*CA**a*F**r*s.pi**p*T3**u*T5**v*s.Rational(c)
        for j in range(hi-l+1):
            out[l+j].append(color*(-(n+1))**j*logmoment(x,w,j))
    raw={i:s.expand(s.Add(*out[i])) for i in range(lo,hi+1)}
    g=prefactors(n)
    return s.expand(sum(e**i*raw[i-j]*g[j] for i in range(lo,hi+1) for j in range(i-lo+1)))

def calculate():
    t,a,b=amplitudes()
    pieces={}
    for k,left,right,mult,n,hi in [('tree',t,t,1,1,3),('one_tree',a,t,2,2,2),
                                    ('two_tree',b,t,2,3,1),('one_one',a,a,1,3,1)]:
        d=tensor(left,right,hi,mult)
        pieces[k]=integral(d,n,hi)
        print(k,len(d),'integrand terms',flush=True)
        if n==3:
            hv=integral(tensor(left,right,hi,mult,False),n,hi)
            pieces[k+'_CDR_minus_4D']=s.expand(pieces[k]-hv)
    pieces['nnlo_pair']=s.expand(pieces['two_tree']+pieces['one_one'])
    pieces['gluon_gg'],pieces['gluon_qq']=gluon_one_tree()
    assert pieces['tree'].coeff(e,0)==3*CF and pieces['tree'].coeff(e,1)==37*CF/3
    assert pieces['one_tree'].coeff(e,-2)==-6*CA*CF
    assert pieces['two_tree'].coeff(e,-4)==pieces['one_one'].coeff(e,-4)==3*CF*CA**2
    # A common phase cancels in |Sp^(1)|^2 but enters twice in the interference.
    return pieces

def serialize(pieces):
    def coeffs(x):
        return {str(i):str(x.coeff(e,i)) for i in range(-5,4) if x.coeff(e,i)}
    return {'scheme':'bare two-parton z dJq/dz = h0^n exp(-neL) K_n, h0 uses MS-bar prefactor, CDR',
            'status':'uncombined two-parton cut, not an infrared-finite coefficient',
            'coefficients':{k:coeffs(x) for k,x in pieces.items()}}

if __name__=='__main__':
    p=calculate()
    (ROOT/'results/v20end_pair.json').write_text(json.dumps(serialize(p),indent=2)+'\n',encoding='utf-8')
    print('K3 pair',p['nnlo_pair'].coeff(e,1))
