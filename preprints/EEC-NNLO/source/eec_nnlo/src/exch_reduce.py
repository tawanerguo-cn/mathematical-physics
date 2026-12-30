"""Analytic second angular integration. Real interval, no unknown constants.
Input g,A,B,m must be rational physical invariants (sum=1, g*m<A*B).
The remaining outer (g,A,B,m) quadrature is not performed here.
"""
import sympy as s
import mpmath as mp
import json
from pathlib import Path
x,Y,w=s.symbols('x Y w')
OUT=Path(__file__).resolve().parents[1]/'results'

def fields(g,A,B,m):
    Z=g*m/(A*B)
    y=B*((1-Z)*x+Z*(1-x))
    h2=4*B**2*x*(1-x)*Z*(1-Z)
    r=A*x
    p=A*(1-x)
    R=g+r
    P=g+B+p
    E=s.expand((R+y)**2-h2)
    H=s.expand((P-y)**2-h2)
    cases=[(g,Y,B-Y,r,p,m),(B-Y,g,Y,p,m,r),(B-Y,p,m,g,Y,r),(B-Y,m,p,Y,g,r)]
    result=[]
    for i,(a,b,c,d,h,f) in enumerate(cases):
        t,u,v=a+b+d,b+c+f,d+h+f
        k=(a*f-c*d)*(a+c+d+f)
        nt=k+b*h*(c-a-d-f)
        nu=-k+b*h*(a-c-d-f)
        nv=2*h*(b*h-(a+c)*(d+f))
        N=s.Poly(-(2*b*(a+d)*(c+f)*v*v+nt*u*v+nu*t*v+nv*t*u),Y)
        den=[2*r*m*(B+m)*(A+m)**2,2*p*r*(A+m)**2,2*g*r*(A+m),2*r*(B+m)*(A+m)][i]
        poly=[R+Y,(R+Y)*(P-Y),(R+Y)**2*(P-Y),Y*(R+Y)**2][i]
        assert s.cancel(2*d*f*t*u*v*v-poly*den)==0
        quot=s.div(N,s.Poly(poly,Y))[0]
        rational=quot.nth(0)+y*quot.nth(1)+(y*y+h2/2)*quot.nth(2)
        S=s.expand(P+R)
        minus=0
        sign=0
        if i==0: plus=N.eval(-R)
        elif i==1:
            minus=N.eval(P)/S
            plus=N.eval(-R)/S
        elif i==2:
            minus=N.eval(P)/S**2
            plus=N.diff().eval(-R)/S+N.eval(-R)/S**2+N.eval(-R)*(R+y)/(S*E)
        else:
            sign=N.nth(0)/(R**2*B*(x-Z))
            plus=N.nth(2)-N.nth(0)/R**2+(N.nth(1)-N.nth(0)/R-R*N.nth(2))*(R+y)/E
        result.append(tuple(s.cancel(a/den) for a in (rational,plus,minus,sign)))
    return E,H,Z,result

def branches(g,A,B,m):
    E,H,Z,res=fields(g,A,B,m)
    a=g+B*Z
    b=E.coeff(x,1)/2
    c=E.coeff(x,2)
    S=2*g+A+B
    t=w/S
    arg=s.cancel(2*t*(a+b*t)/(1-c*t*t))
    delta=s.cancel((a*(1+c*t*t)+2*b*t)/(1-c*t*t))
    assert s.cancel(E.subs(x,arg)-delta**2)==0
    assert arg.subs(w,1)==1 and s.expand(H-E.subs(x,1-x))==0
    cases=[]
    for i,row in enumerate(res):
        out=[]
        endpoint=[0,0]
        for j,r in enumerate(row):
            if not r:continue
            D=[1,s.sqrt(E),s.sqrt(H),1][j]
            a0=s.cancel(x*r).subs(x,0)
            a1=s.cancel((1-x)*r).subs(x,1)
            if j in (1,2):
                a0/=D.subs(x,0)
                a1/=D.subs(x,1)
            if j==3:a0=-a0
            endpoint[0]+=a0
            endpoint[1]+=a1
            maps=[(w,1,1)] if j==0 else [(arg,delta,1)] if j==1 else [(1-arg,delta,-1)] if j==2 else [(Z*w,-1,1),(Z+(1-Z)*w,1,1)]
            for T,root,orientation in maps:
                density=s.cancel((s.cancel(r.subs(x,T))/root-a0/T-a1/(1-T))*T.diff(w)*orientation)
                if not density:continue
                assert not s.denom(density).subs(w,0)==0 and not s.denom(density).subs(w,1)==0
                logarg=s.cancel([A*m*T,A**2*T*(1-T),g*A*T,A**2*T*T][i])
                out.append((density,logarg))
        assert endpoint==[0,0]
        cases.append(out)
    return cases,(E,H,Z,res)

def val(a):
    a=s.N(a,mp.mp.dps+10)
    return mp.mpc(*[str(t) for t in a.as_real_imag()])

def roots(poly):
    if s.degree(poly,w)==0:return {}
    r=s.roots(poly,w)
    assert sum(r.values())==s.degree(poly,w)
    return r

def split_log(expr):
    num,den=s.fraction(s.cancel(expr))
    coef=mp.mpf(1)
    logs={}
    for poly,sgn in ((num,1),(den,-1)):
        a=s.Poly(poly,w)
        k0=min(k[0] for k,c in a.terms())
        coef*=val(a.nth(k0))**sgn
        for x,k in roots(poly).items():
            logs[x]=logs.get(x,0)+sgn*k
    assert coef.real>0 and coef.imag==0
    assert all(r.is_real and (r<=0 or r>=1) for r in logs)
    return mp.log(coef),[(val(r).real,k) for r,k in logs.items() if k]

def polynomial_log(n,a):
    if a==0:return -mp.mpf(1)/(n+1)**2
    if a==1:return -mp.harmonic(n+1)/(n+1)
    j=mp.log1p(-1/a)
    t=j
    for k in range(1,n+2):t=a*t+mp.mpf(1)/k
    return (j-t)/(n+1)

def pole_log(b,a):
    if a==0:return mp.polylog(2,1/b)
    if a==1:return -mp.polylog(2,1/(1-b))
    if abs(a-b)<mp.sqrt(mp.eps):return mp.log1p(-1/a)**2/2
    z=1-b/a
    t=1-1/a
    return mp.log(t)*mp.log(1-t/z)+mp.polylog(2,t/z)-mp.polylog(2,1/z)

def integrate_branch(expr,logarg):
    """Integrate rational R(w), R(w) log(logarg(w)), partial fractions and Li_2."""
    c,ls=split_log(logarg)
    num,den=s.fraction(expr)
    q=s.div(num,den,w)[0]
    plain=mixed=mp.mpc(0)
    for (n,),coeff in s.Poly(q,w).terms():
        plain+=val(coeff)/(n+1)
        mixed+=val(coeff)*sum(k*polynomial_log(n,a) for a,k in ls)
    for pole,power in roots(den).items():
        b=val(pole)
        assert b.imag or b.real<0 or b.real>1
        # Expand numerator/denominator at a pole by local Taylor coefficients.
        numt=[val(s.diff(num,w,i).subs(w,pole))/mp.factorial(i) for i in range(power)]
        dent=[val(s.diff(den,w,power+i).subs(w,pole))/mp.factorial(power+i) for i in range(power)]
        co=[]
        for i in range(power):
            co.append((numt[i]-sum(co[j]*dent[i-j] for j in range(i)))/dent[0])
        for j in range(1,power+1):
            q=co[power-j]
            if j==1:
                plain+=q*mp.log(1-1/b)
                mixed+=q*sum(k*pole_log(b,a) for a,k in ls)
            else:
                plain+=q*((1-b)**(1-j)-(-b)**(1-j))/(1-j)
                # Integrate by parts after subtracting the endpoint value of the primitive.
                # For ln w or ln(1-w), subtraction differentiates to a nonsingular rational kernel.
                for a,k in ls:
                    if a==0:
                        term=sum((-b)**(n-j)*(((1-b)**(1-n)-(-b)**(1-n))/(1-n) if n!=1 else mp.log(1-1/b)) for n in range(1,j))
                        mixed+=q*k*term/(1-j)
                    elif a==1:
                        term=sum((1-b)**(n-j)*(((1-b)**(1-n)-(-b)**(1-n))/(1-n) if n!=1 else mp.log(1-1/b)) for n in range(1,j))
                        mixed+=q*k*term/(1-j)
                    elif abs(a-b)<mp.sqrt(mp.eps):
                        term=((1-b)**(1-j)-(-b)**(1-j))/(1-j)
                        mixed+=q*k*(mp.log1p(-1/a)*(1-b)**(1-j)-term)/(1-j)
                    else:
                        t=mp.log1p(-1/a)
                        for n in range(1,j):
                            h=((1-b)**(1-n)-(-b)**(1-n))/(1-n) if n!=1 else mp.log(1-1/b)
                            t=(t-h)/(a-b)
                        mixed+=q*k*(mp.log1p(-1/a)*(1-b)**(1-j)-t)/(1-j)
    return plain,mixed+plain*c

def calculate(g,A,B,m):
    data=tuple(map(s.Rational,(g,A,B,m)))
    if sum(data)!=1 or min(data)<=0 or g*m>=A*B:raise ValueError('invalid invariants')
    cases,(E,H,Z,fields0)=branches(*data)
    result=[]
    for i,case in enumerate(cases):
        pairs=[integrate_branch(*args) for args in case]
        fig=[sum(p) for p in zip(*pairs)]
        assert max(abs(z.imag) for z in fig)<mp.mpf('1e-23')
        result.append([z.real for z in fig])
    return result

def direct(g,A,B,m):
    """Original lambda variable with unsubtracted rational branches at high precision."""
    E,H,Z,F=fields(g,A,B,m)
    out=[]
    for i,(a,b,c,d) in enumerate(F):
        fn=s.lambdify(x,a+b/s.sqrt(E)+c/s.sqrt(H)+s.sign(x-Z)*d,'mpmath')
        arg=s.lambdify(x,[A*m*x,A**2*x*(1-x),g*A*x,A**2*x*x][i],'mpmath')
        def integrand(t,mixed):
            with mp.extradps(mp.mp.dps+15):
                if t==0 or t==1:return mp.mpf(0)
                return fn(t)*(mp.log(arg(t)) if mixed else 1)
        grid=[0,val(Z).real,1]
        out.append([mp.quad(lambda t:integrand(t,j),grid) for j in range(2)])
    return out

def main():
    mp.mp.dps=38
    results={}
    for sample in [('.1','.3','.4','.2'),('.32','.23','.31','.14'),('.15','.4','.25','.2')]:
        data=tuple(map(s.Rational,sample))
        exact=calculate(*data)
        ref=direct(*data)
        dev=max(abs(a-b) for u,v in zip(exact,ref) for a,b in zip(u,v))
        print(sample,mp.nstr(dev,8),flush=True)
        assert dev<mp.mpf('1e-23')
        results[','.join(sample)]=dict(dilogarithms=exact,polar_quadrature=ref,max_abs_dev=dev)
    (OUT/'exch_reduce.json').write_text(json.dumps(dict(dps=mp.mp.dps,keys='g,A,B,m',
        pairs=['12','13','23','24'],columns=['C40','C40 log insertion, with 24 symmetrized'],
        points=results),default=str,indent=2)+'\n')

if __name__=='__main__':
    main()
