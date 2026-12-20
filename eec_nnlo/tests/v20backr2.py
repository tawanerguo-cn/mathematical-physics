"""Independent normalization and endpoint checks for the hard m=2 branch."""
from v20rfguard import guard
if __name__=='__main__':guard(840)
from v20backr2_sum import *
from v20backr2_taylor import reduce_angle,angular
from v20backr2_gamma import setz,transverse,radial
from v20backr2_center import split0
from flint import fmpq as Q
from math import prod
import mpmath as mp
import gzip

def reconstruction():
    E=convert(edges()+list(bulk()))
    assert not check(E)
    A=json.loads((results/'v20backsolve.json').read_text(encoding='utf8'))['solutions']
    ref={}
    for n,t in A.items():
        for d,rows in t.items():
            for c,m,j,v in rows['RV']:
                if m==2 and not j:ref[c,int(n),-int(d)]=sp.sympify(v)
    P={(c,n,j):E.get((c,n,0,j),0) for c in colors for n in(-1,0)for j in range(-5,-2)}
    bad=[[c,n,j,str(sp.expand(v-ref.get((c,n,j),0)))]for(c,n,j),v in P.items()
         if sp.expand(v-ref.get((c,n,j),0))]
    assert not bad,bad
    return dict(reference='v20backsolve.json',n=[-1,0],powers=[-5,-4,-3],tests=len(P),nonzero=len(ref))

def angular_massive():
    # Check the massive line after an independent Laplace Gaussian parameterization.
    mp.mp.dps=55
    h=mp.mpf('1.36');b=h-1;x=mp.mpf('0.62');y=mp.mpf('1.17')
    P=x+y;S=1+P;q=x/P;M=x*y/(S*P**2)
    A=x*y/(S*P);L=(x,y,1+x,1+y,P,S)
    def poly(a):return mp.polyval([mp.mpf(str(t))for t in a.coeffs()[::-1]],b)
    vals=[]
    for p,c in [(-1,1),(-1,2),(0,2),(1,3),(2,4),(3,5)]:
        val=mp.mpf(0)
        for tag,mon,lam,w in angular('XG',p,-c):
            a=poly(w.u)/poly(w.v)*mp.gamma(1-b)
            a*=prod(v**k for k,v in zip(mon,L))
            if not lam:val+=a*M**b
            else:
                l,j,r=lam
                def f(t):return t**l*(1+t)**(j-2*b)*(y+P*(1+x)*t)**(r+b)
                val+=a*(x/(S*P**2))**b*mp.quad(f,[0,1,mp.inf])
        def density(t):
            # Integral over t^p of an isotropic shifted Gaussian.
            return (t**(c-1-p-h)*mp.exp(-t*M)*mp.hyp1f1(-p,h,-t*q*q))
        goal=A**c*mp.rf(h,p)*mp.quad(density,[0,1,mp.inf])/mp.gamma(c)
        vals.append(abs(val/goal-1))
    assert max(vals)<mp.mpf('1e-18'),vals
    return dict(examples=len(vals),relative=mp.nstr(max(vals),5))

def source_audit():
    count=Counter();powers=Counter()
    for i in sorted(axes()):
        with gzip.open(path(i),'rb')as fp:
            for line in fp:
                if line.startswith(b'["axis"'):
                    _,j,kind,*a=json.loads(line)
                else:
                    h=line.split(b',',3)
                    count[kind,int(h[2])]+=1
                    powers[int(h[1])]+=1
    assert sum(powers.values())==11106955
    assert max(powers)<=6
    return dict(families=len(axes()),terms=sorted([*k,n]for k,n in count.items()),powers=sorted(powers.items()))

def regularization():
    # A single analytic function on each sector has independent Taylor
    # moments. Compare the literal ordered CT to the overlap formula.
    a,c=sp.symbols('a c');X=sp.Rational(7,5);Y=sp.Rational(-4,3)
    def ct(p,s,k=0):return sp.expand(sp.series(p,s,0,k+1).removeO()).coeff(s,k)
    def loc(F,x,y):
        return ct(ct(sp.expand(F),x),y)
    ok=0
    for den in (a,c,a*c,a*(a+c),c*(a+c),a+c):
        F=(1+2*a+3*c+5*a*c-a**2+7*c**2)/den
        J=loc(F,a,c)
        Ax=ct(F,a,-1);Ay=ct(F,c,-1)
        Rp=sp.cancel((a+c)*F).subs(c,-a)
        A=ct(Ax,c,-1);B=ct(Ay,a,-1)
        pred=(J+ct(Rp,a,1)/2-(ct(Ax,c)*X+ct(Ay,a)*Y)/2-ct(Rp,a)*(X+Y)/4
              +(A+B)*X*Y/4-(A-B)*(Y**2-X**2)/8)
        H=F*(2-a*X-c*Y+(a*X+c*Y)**2/2)/2
        assert loc(H,a,c)/2+loc(H,c,a)/2==pred
        ok+=1
    return ok

def main():
    out=dict(ordered_ct=regularization(),massive=angular_massive())
    print(out,flush=True)
    out['source']=source_audit()
    if all(result(f'bulk_{i:03d}').is_file()for i in range(len(groups()))):
        out['reference']=reconstruction()
    result('check').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(out)
if __name__=='__main__':main()
