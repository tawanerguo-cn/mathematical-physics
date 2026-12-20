"""Higher integer projections of secondary-containing pairs by polynomial tensor reduction."""
from pathlib import Path
from functools import lru_cache
from math import comb
import sympy as s
import json
from moments_reduce import root,w,r,a,L
from moments_1d import clean,integ,X,Y,Z
from moments_gpl import reduce
from moments_exact import at_one

# Coefficient ring with formal angular monomials v^i * j^l * (4 S r m)^(l/2).
ring,aa,rho,ww=s.polys.rings.ring([a,r,w],s.QQ)
d=1-rho
k=1+rho
b=k-aa
x=1-ww*aa
S=(1-ww)*(1-ww*rho)
m=(aa-rho)*(1-aa)
ab=aa*b
beta=4*S*rho*m
F=m*ww**2*(aa**2+b**2)+2*(1+rho*ww**2)*S*ab
G0=(F+2*S*ab)*d**2
Gt=4*S*m*(2*rho*ww**2*ab-k**2)
Gv=(F-6*S*ab)*d**2-Gt
Gm=2*(b-aa)*(ww**2*(k-2*rho*ww)*ab-k*(2-k*ww))
G={(0,0):G0,(2,0):Gv,(1,1):Gm}
# j^2 coefficient of G does not carry the explicit factor of rho in beta.
U={(0,0):d*(b-rho*ww),(1,0):b*k-2*rho-rho*(b-aa)*ww,(0,1):ring.one}
def mul(f,g):
    z={}
    for (i,j),c in f.items():
        for (l,n),e in g.items():z[i+l,j+n]=z.get((i+l,j+n),0)+c*e
    return z
def avg(f,shift=0):
    out={}
    for (i,j),c in f.items():
        if j%2:continue
        h=j//2+shift
        u=c*beta**(j//2)*comb(2*h,h)/4**h
        for l in range(h+1):
            out[i+2*l]=out.get(i+2*l,0)+(-1)**l*comb(h,l)*u
    return out

@lru_cache(None)
def V(i,p,quadratic=False):
    # Scalar v moments distinguishing single factors and quadratic factors.
    if not p:return s.Rational(1-i%2,i+1)
    if quadratic:
        if i%2:return s.Integer(0)
        if i:return ((1+r)**2*V(i-2,p,True)-V(i-2,p-1,True))/(1-r)**2
        if p==1:return -L/(2*(1-r)*(1+r))
        return ((4*r)**(1-p)+(2*p-3)*V(0,p-1,True))/(2*(p-1)*(1+r)**2)
    if i:return (V(i-1,p-1)-(1+r)*V(i-1,p))/(1-r)
    if p==1:return -L/(2*(1-r))
    return (s.Rational(1,2**(p-1))-(2*r)**(1-p))/(2*(1-p)*(1-r))

def integrand(n,only_ss=False):
    ps={(0,0):d*x*k-U[0,0],(1,0):d**2*x-U[1,0],(0,1):-ring.one}
    for _ in range(n+1):ps=mul(ps,U)
    ss={(0,0):ring.one,(2,0):-ring.one}
    out=[ring.zero,ring.zero]
    sp=(1-r)**(n+5)*r**n*(1+r)**(2*n+1)
    for channel,A in enumerate([ps,ss]):
        if only_ss and channel==0:continue
        fac=3*ww*rho*(4*rho)**n*d**(n+4)*(1 if only_ss else x**(n+1)) if channel else 6
        for h,shift in [(mul(G,A),0),(mul({(0,0):Gt},A),1)]:
            for i,c in avg(h,shift).items():
                f=s.Poly(s.cancel(s.together(V(i,n+1,channel)*sp)),L)
                for (j,),value in f.terms():out[j]+=c*fac*ring.from_expr(value)
    den=(1-r)**(2*n+8)*r**(n+1)*(1+r)**(2*n+1)*a**2*(1+r-a)**2
    return [q.as_expr()*s.Rational(3,4) for q in out],den

def decomp(n):
    raw,den=integrand(n)
    out={}
    for j,num in enumerate(raw):
        for (i,),coef in s.Poly(num,w).terms():
            expr=s.cancel(coef/den)
            print('apart',n,j,i,s.factor(s.denom(expr)),flush=True)
            out[f'{i},{j}']=str(s.apart(expr,r))
    (root/f'data/moments_higher{n}_apart.json').write_text(json.dumps(out,indent=2))

def one(n):
    data=json.loads((root/f'data/moments_higher{n}_apart.json').read_text())
    tot=[0,0,0]
    t=s.symbols('t')
    for i in range(max(int(g.split(',')[0]) for g in data)+1):
        t0,t1=(s.sympify(data.get(f'{i},{j}','0'),locals={'r':r,'a':a}) for j in (0,1))
        residue=sum(tr*r for tr in s.Add.make_args(t0) if s.fraction(tr)[1].subs(r,0)==0)
        M=[s.cancel(residue)]
        for j in [0,1]:
            M.append(clean(sum(integ(tr,j+l) for l,q in enumerate((t0,t1)) for tr in s.Add.make_args(q))))
        poly=s.Poly(s.rf(t-i,n)/s.factorial(n),t)
        Li=[a/(1-a),X,Y,Z]
        for _ in range(n-1):Li.insert(0,s.cancel(a*s.diff(Li[0],a)))
        W=[(-2)**j*sum(c*(Li[n+j-k]-sum(a**l*s.Integer(l)**(k-j-1) for l in range(1,i+1)))
                      for (k,),c in poly.terms())/a**(i+1) for j in range(3)]
        print(i,len(str(W[0])),[len(str(v)) for v in M],flush=True)
        for j in range(3):
            tot[j]+=sum(M[k]*W[j-k] for k in range(j+1))
    out=[clean(t) for t in tot]
    (root/f'data/moments_higher{n}_1d.json').write_text(json.dumps(list(map(str,out)),indent=2))
    return out

if __name__=='__main__':
    import sys
    n=int(sys.argv[1])
    decomp(n)
    one(n)
