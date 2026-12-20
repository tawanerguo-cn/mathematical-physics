"""Exact dimensional reduction of leading-nf moments to one-dimensional quadrature."""
import sympy as s
from pathlib import Path
import sys,json,time
w,r,a,L=s.symbols('w r a L')
root=Path(__file__).resolve().parents[1]
def integrand():
    b=1+r-a
    x=1-w*a
    S=(1-w)*(1-w*r)
    ab=a*b
    k=1+r
    d=1-r
    m=(a-r)*(1-a)
    q=(b-a)/d
    # Dimensionless h without PP. Integrate a from r to 1 instead of t.
    # f,g0,gv,gt scaled by w^2. X and Y scaled by 1/w.
    f=m*w**2*(1/a**2+1/b**2)+2*(1+r*w**2)*S/ab
    beta=4*S*r*m/d**2 # beta_l^2 / w^2
    h=r*q*(2-w*k)
    D=(h+w*r*d)/k # d_l/w
    P=w*r*x+2*(b-w*r)*(a*(1-w*k)+w*r)/k # P_l*x/w
    g0=f+2*S/ab
    gt=4*S*m/d**2*(2*r*w**2/ab-k**2/ab**2)
    gv=f-6*S/ab-gt
    gmix=2*q*(w**2*(k-2*r*w)/ab-k*(2-k*w)/ab**2) # gmix_l*w^3
    Q0=4*r**2*w*x
    Qv=2*k*D**2
    Qt=2*k*beta
    Qmix=4*k*D
    i=-L/(2*k*d)
    j=(k*k*i-1)/d**2
    l=(k*k*j-s.Rational(1,3))/d**2
    ans=g0*(Q0*i+Qv*j+Qt*(i-j)/2)+gv*(Q0*j+Qv*l+Qt*(j-l)/2)+gt*(Q0*(i-j)/2+Qv*(j-l)/2+3*Qt*(i-2*j+l)/8)+beta*gmix*Qmix*(j-l)/2
    return 3*d*(P*f-s.Rational(3,4)*ans)
if __name__=='__main__':
    h=integrand()
    print('built',len(str(h)), flush=True)
    p,q=s.fraction(s.cancel(s.together(h)))
    print('cancelled',s.factor(q),s.Poly(p,w).degree(),flush=True)
    print("limit",s.factor(p.subs(r,0)/q.subs(r,0)),flush=True)
    out={}
    for (i,j),c in s.Poly(p,w,L).terms():
        t=time.time()
        expr=s.factor(c/q/r)
        print(i,j,expr if len(str(expr))<260 else s.fraction(expr)[1],flush=True)
        # partial fraction decomposition in r
        terms=s.apart(expr,r)
        out['%d%d'%(i,j)]=str(terms)
        print("time",time.time()-t,len(str(terms)),flush=True)
    (root/'data/moments_apart.json').write_text(json.dumps(out,indent=2))
