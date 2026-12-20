"""Exact zeta-valued coefficients of the double angular insertions, with no hard moments."""
from v19angular import *
from mpmath import mp
from v19extend import rate
Z3,Z4=s.symbols('Z3 Z4')
def cut(t):
    p=s.Poly(t,b)
    return sum(c*b**i for (i,),c in p.terms() if i<=4).expand().subs(Z**2,5*Z4/2).expand()
def inv(x,y):return sum(((-y*b)**n/s.Integer(x)**(n+1))for n in range(5))
def G0(x):
    return 1+Z*(x*b)**2/2-Z3*(x*b)**3/3+9*Z4*(x*b)**4/16
def B0(i,j):
    # Gamma(1+ib)Gamma(1+jb)/Gamma(1+(i+j)b)
    x=G0(i+j)-1
    return cut(G0(i)*G0(j)*cut(1-x+x*x))
def split(i,j):
    x,y=i*b,j*b
    W=B0(i,j);u=cut(W*inv(1,i+j));v=cut(u*inv(2,i+j))
    w=cut(v*(1+x)*(1+y)*inv(3,i+j))
    return [cut(2*W/j+b*(-2*u+(1+b)*(1+y)*v)),
            cut(W*(s.Rational(1,i)+s.Rational(1,j))+b*(w-2*u)),cut(b*(u-2*w*inv(1,1)))]
def jets():
    q,g,p=split(2,2)
    L=G0(2)/2;M=G0(4)/4
    X=split(4,2);Y=split(2,4)
    c=[2*F,2*N];d=[F*q-c[0]*L,N*g+f*p-c[1]*L]
    blocks={}
    for i in (0,1):
        v=c[i]*((c[i]-N)*L**2+M*(N*L-d[1]))
        for m,j,k,w in ([(0,0,1,F)] if not i else [(1,1,1,N),(2,0,0,f)]):
            for a,t,x in [(j,k,X[m]),(k,j,Y[m])]:
                v+=w*x*(d[a]-(c[i]+c[a]-c[t])*L/2)
        blocks[['q','g'][i]]=cut(v/2)
    blocks['qq']=cut(d[0]**2)
    blocks['qg']=cut(d[0]*d[1])
    out={}
    for tag,x in blocks.items():
        assert not x.coeff(b,0) and not x.coeff(b,1)
        out[tag]=[[s.factor(y)for y in rows(cut(x*(1-Z*b*b)).coeff(b,j))[:5]]for j in (2,3,4)]
    return out
def run():
    out=jets();mp.dps=50
    exact=rate(mp.mpf('1e-9'))
    vals={Z:s.zeta(2),Z3:s.zeta(3),Z4:s.zeta(4),b:s.Rational(1,10**9)}
    err=mp.zero
    for (tag,v),y in zip(out.items(),exact):
        print(tag,v)
        for z,a in zip(zip(*v),y):
            coeff=sum(b**i*t for i,t in enumerate(z))
            err=max(err,abs(mp.mpf(str(coeff.subs(vals).evalf(46)))-a*mp.exp(-2*mp.euler*mp.mpf('1e-9'))/mp.gamma(1+mp.mpf('1e-9'))**2))
    print(err)
    assert err<mp.mpf('1.e-22')
    return dict(note='k^2 included, stripped hard x,y,z powers, no leg multiplicities',powers=[-2,-1,0],colors=['FFF','FFA','FAA','FFf','FAf'],jets=out,check=err)
if __name__=='__main__':
    (root/'results/v19jets.json').write_text(json.dumps(run(),default=str,indent=1)+'\n')
