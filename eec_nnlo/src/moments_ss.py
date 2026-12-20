"""Separate SS moments, integrated before the angle measurement. No PS input until subtraction."""
import sympy as s
from moments_higher import integrand,w,a,r,L,root
from moments_gpl import reduce
from moments_exact import at_one, finite
import json

def integrate(n):
    num,den=integrand(n,only_ss=True)
    k=1+r
    q=s.cancel(den/(a**2*(k-a)**2))
    vals=[0,0]
    for ix,p in enumerate(num):
        for (j,),c in s.Poly(p,w).terms():
            # Symmetrize in a<->k-a. The input should already have this symmetry.
            assert s.expand(c-c.subs(a,k-a))==0
            # Extract principal parts 1/a^j and 1/(k-a)^j.
            u=s.cancel(c.subs(a,0)/k**2)
            t=s.cancel((c.diff(a).subs(a,0)+2*k*u)/k**2)
            poly=s.cancel((c-u*((k-a)**2+a**2)-t*k*(k-a)*a)/(a**2*(k-a)**2))
            partial=2*u*(1/r-1)-2*t*L+sum(g*(1-r**(i+1))/(i+1) for (i,),g in s.Poly(poly,a).terms())
            basis=partial*L**ix/(j+1)
            vals[0]+=basis
            vals[1]+=basis*(L-s.Rational(2,j+1))
    result=[]
    for v in vals:
        terms=sum(s.factor(s.cancel(g/q))*L**i for (i,),g in s.Poly(v,L).terms()).subs(r,a)
        c,gpl=reduce(terms)
        for t in range(4):
            finite[(-1,)+(0,)*t]=s.log(2) if t==0 else (-1)**t*(1-s.Rational(1,2**t))*s.zeta(t+1)
        result.append(s.expand(c+sum(g*at_one(u) for u,g in gpl.items())))
    J,T=result
    return [s.Integer(0),s.expand(2*J/3),s.expand((2*T-10*J/3)*4/9)]

def main():
    out=[]
    for n,name in enumerate(['exact','higher1','higher2']):
        ss=integrate(n)
        mixed=json.loads((root/f'results/moments_{name}.json').read_text())
        ps=[s.expand(s.sympify(t['exact'])-c) for t,c in zip(mixed['PS_SS'],ss)]
        print(n,ss,ps,flush=True)
        out.append({ch:[dict(exact=str(q),decimal=str(q.evalf(42))) for q in z] for ch,z in {'PS':ps,'SS':ss}.items()})
    (root/'results/moments_secondary.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':main()
