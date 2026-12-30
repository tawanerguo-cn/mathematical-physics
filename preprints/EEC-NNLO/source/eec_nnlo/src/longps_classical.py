"""Collapse the complete sign orbits to one real variable and extract the endpoint series."""
import json
from itertools import product
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
z,l,y,Z,T,U,V,B,S=s.symbols('z l y Z T U V B S')
# l=ln z, y=ln(1-z), Z=zeta2, T=zeta3, U=Li2(z), V=Li3(z), B=Li3(1-z), S=G(0,1,1;t)
symbols=[l,y,Z,T,U,V,B]
def reduce(row):
    orb={}
    p2=1-1/z
    def poly(tab):
        assert all(not k%2 for k,n,d in tab)
        return sum(s.Rational(n,d)*p2**(k//2) for k,n,d in tab)
    for word,j,h,k,(num,den) in row:
        key=(tuple(map(abs,word)),j,h,k)
        terms=orb.setdefault(key,{})
        assert tuple(word) not in terms
        terms[tuple(word)]=s.cancel(poly(num)/poly(den))
    f=U+y**2/2
    g=V+B-T-Z*y+l*y**2/2-y**3/6
    basis={():1,(1,):-y,(1,1):y**2/2,(0,1):f,(0,0,1):g,
           (0,1,1):S,(1,0,1):-y*f-2*S}
    expr=0
    for (word,j,h,k),terms in orb.items():
        expected=set(product(*[(1,-1) if i else (0,) for i in word]))
        assert set(terms)==expected and len(set(terms.values()))==1
        expr+=terms[tuple(word)]*basis[word]*l**j*Z**h*T**k/2**word.count(0)
    p=s.Poly(s.cancel(expr),*symbols,S)
    out=[]
    for mon,c in p.terms():
        assert not mon[-1]
        r=s.factor(c)
        n,d=s.fraction(r)
        # d=D0*z^a*(1-z)^b
        m=0
        while not n.is_zero and d.subs(z,0)==0:
            d=s.cancel(d/z);m+=1
        t=0
        while d.subs(z,1)==0:
            d=s.cancel(d/(1-z));t+=1
        assert d.is_Integer
        if d<0:n=-n;d=-d
        out.append([mon[:-1],[int(k) for k in s.Poly(n,z).all_coeffs()],int(d),m,t])
        print(s.prod(u**a for u,a in zip(symbols,mon)),'=',r)
    return p.as_expr(),out

def limits(expr,back=False,nterms=4):
    from sympy import harmonic
    u,L=s.symbols('u L')
    d=16
    l1=-sum(u**j/j for j in range(1,d+1))
    A=sum(u**j/j**2 for j in range(1,d+1))
    F=sum(u**j/j**3 for j in range(1,d+1))
    G=s.zeta(3)-sum(u**k*((s.zeta(2)-harmonic(k-1,2))/k+harmonic(k-1)*(L-1/s.Integer(k))/k) for k in range(1,d+1))
    rules={z:1-u if back else u,l:l1 if back else L,y:L if back else l1,
           Z:s.zeta(2),T:s.zeta(3),U:s.zeta(2)-A-l1*L if back else A,V:G if back else F,B:F if back else G}
    p=s.cancel(expr.subs(rules))
    n,d=s.fraction(p)
    n=s.Poly(n,u)
    d=s.Poly(d,u)
    shift=min(k[0][0] for k in d.terms())
    c={}; ans={}
    for i in range(shift+nterms):
        c[i]=s.expand((n.nth(i)-sum(c[j]*d.nth(i+shift-j) for j in range(i)))/d.nth(shift))
        if c[i]:
            assert i>=shift-1
            ans[i-shift]=str(c[i])
    return ans

def main():
    rows=json.loads((ROOT/'results/longps_hpl.json').read_text())
    reports={}
    for name,row in zip(['A_Pg','L_PS'],rows):
        print(name,flush=True)
        expr,r=reduce(row)
        reports[name]=dict(poly=r,small=limits(expr),back=limits(expr,True))
        print(name,reports[name]['small'],reports[name]['back'])
    out={'symbols':['log(z)','log(1-z)','zeta(2)','zeta(3)','Li2(z)','Li3(z)','Li3(1-z)'],
         'encoding':'[exponents, decreasing numerator coefficients, D, a, b], denominator D z^a (1-z)^b. Small and back keyed by powers of distance, L=log(distance).',
         'scope':'Only mixed pair, longitudinal smearing G_L=3F-2G. A_Pg residue and L_PS finite part, no massless matching constant.',**reports}
    (ROOT/'results/longps_classical.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
