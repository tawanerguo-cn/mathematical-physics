"""One-dimensional rational-polylogarithmic form for C-weighted PS+SS."""
import sympy as s
from moments_reduce import a,r,L,root
from functools import lru_cache
from math import comb,factorial
import json
X,Y,Z,x,y,z,T=s.symbols('X Y Z x y z T')
gens=(L,X,Y,Z,x,y,z,T)
PL={1:[0,X,Y,Z],-1:[0,x,y,z],a-1:[0,-X,-Y-X**2/2,T]}
@lru_cache(None)
def I(b,n,k):
    # pole at r=b
    if n==1:
        return -sum(comb(k,j)*(-1)**j*factorial(j)*L**(k-j)*PL[b][j+1] for j in range(k+1))
    v=(k*I(b,n-1,k-1) if k else 0)-(n-2)*I(b,n-1,k)-a*L**k/(a-b)**(n-1)
    return v/((n-1)*b)
def integ(term,k):
    up,dn=s.fraction(term)
    order=s.Poly(dn,r).degree()
    if order==0:
        z=s.Poly(term,r)
        return sum(c*a**(i+1)*sum(L**(k-j)*(-1)**j*factorial(j)*comb(k,j)/s.Integer(i+1)**(j+1)
                   for j in range(k+1)) for (i,),c in z.terms())
    for b in [0,-1,1,a-1]:
        if dn.subs(r,b)==0:
            coef=up/s.factor(s.Poly(dn,r).LC())
            assert not coef.has(r)
            if b==0:
                assert order==1
                return coef*L**(k+1)/(k+1)
            return coef*I(b,order,k)
    raise ValueError(term)
def clean(p):
    nums,den=s.fraction(s.together(p))
    # Avoid exponential expansion of nested products.
    ring=s.polys.rings.ring(list(gens)+[a],s.QQ)[0]
    q=s.Poly(ring.from_expr(nums).as_expr(),*gens)
    out=0
    for mon,num in q.terms():
        c=s.factor(s.cancel(num/den))
        out+=c*s.prod(g**k for g,k in zip(gens,mon))
    return out
def parts():
    data=json.loads((root/'data/moments_apart.json').read_text())
    tot=[0,0,0]
    for i in range(7):
        t0=s.sympify(data[f'{i}0'],locals={'r':r,'a':a})
        t1=s.sympify(data[f'{i}1'],locals={'r':r,'a':a})
        residue=sum(tr*r for tr in s.Add.make_args(t0) if s.fraction(tr)[1].subs(r,0)==0)
        M=[s.cancel(residue)]
        for j in [0,1]:
            v=clean(sum(integ(tr,j+l) for l,q in enumerate((t0,t1)) for tr in s.Add.make_args(q)))
            M.append(v)
        W=[(-2)**k*(func-sum(a**j/s.Integer(j)**(k+1) for j in range(1,i+1)))/a**(i+1)
            for k,func in enumerate((X,Y,Z))]
        print(i,[len(str(v)) for v in M],flush=True)
        for j in range(3):
            tot[j]+=sum(M[k]*W[j-k] for k in range(j+1))
    return [clean(t) for t in tot]
if __name__=='__main__':
    out=parts()
    for c in out:print('final',len(str(c)),c if len(str(c))<1500 else '')
    (root/'data/moments_1d.json').write_text(json.dumps([str(u) for u in out],indent=2))
