"""Exact Hermite reduction on Y^2=F. Rational representatives even for nonsplit poles."""
from v8trace import P,Q,root,log,json,canonical,array,sample,system
from math import prod
from collections import Counter
one=P([1]);x=P([0,1])
def pol(s):return P(list(map(Q,s)))
def add(a,b):return canonical(a[0]*b[1]+b[0]*a[1],a[1]*b[1])
def inverse(n,d):
    g,u,_=n.xgcd(d)
    assert g==one
    return u
def diffY(a,F):
    n,d=a
    return canonical(F*(n.derivative()*d-n*d.derivative())+F.derivative()*n*d/2,d**2)
def basis(F):
    return [one,x,x**3+x**2*(F[5]/(2*F[6])),x**4+x**2*(F[4]/(2*F[6])-3*F[5]**2/(8*F[6]**2))]
def reduce(n,d,F):
    assert F.degree()==6 and F.gcd(F.derivative())==one
    assert n.gcd(d)==one
    poly,rem=divmod(n,d)
    g=P(),one
    poles=[]
    for p,j in d.factor()[1]:
        k=p**j
        num=(rem*inverse(d//k,k))%k
        ram=not F%p
        for m in range(j,int(not ram),-1):
            e=m if ram else m-1
            b=F.derivative()*(Q(1,2)-m) if ram else -e*F*p.derivative()
            u=(num*inverse(b,p))%p
            g=add(g,(u,p**e))
            A=F*(u.derivative()*p-e*u*p.derivative())+F.derivative()*u*p/2
            if ram:
                assert not A%p
                A=A//p
            assert not (num-A)%p
            num=(num-A)//p
        if ram:poly+=num
        else:
            a,b=divmod(num,p)
            poly+=a
            if b:poles.append((b,p))
    while poly.degree()>=5:
        k=poly.degree()-5
        a=x**k*(poly[k+5]/((k+3)*F[6]))
        g=add(g,(a,one))
        poly-=diffY((a,one),F)[0]
    coeff=[poly[i] for i in (0,1,3,4)]
    inf=(poly-sum(a*u for a,u in zip(coeff,basis(F))))[2]
    verify(n,d,F,g,poles,coeff,inf)
    return g,poles,coeff,inf
def verify(n,d,F,g,poles,coeff,inf):
    reduced=inf*x*x+sum(a*u for a,u in zip(coeff,basis(F)))
    out=add(diffY(g,F),(reduced,one))
    seen=one
    for b,p in poles:
        assert p.degree()>b.degree()>=0 and (F*seen*b*p.derivative()).gcd(p)==one
        out=add(out,(b,p))
        seen*=p
    assert n*out[1]==d*out[0]
def su3():
    F=Q(4,3);f=Q(5,2)
    return dict(FFF=F**3,FFA=3*F**2,FAA=9*F,FFf=F**2*f,FAf=3*F*f,S=Q(40,99))
def combine(data):
    a=P(),one
    for c,w in su3().items():
        n,d=map(pol,data[c]['R'])
        a=add(a,(n*w,d))
    return a
def pack(n,d,F):
    g,poles,coeff,inf=reduce(n,d,F)
    return dict(G=list(map(array,g)),poles=[list(map(array,u)) for u in poles],compact=list(map(str,coeff)),infinity=str(inf),
                finite_pole_pairs=sum(p.degree() for _,p in poles))
def run(data):
    F=pol(data['F'])
    out={}
    for c,e in list(data['colors'].items())+[('SU3',dict(R=list(map(array,combine(data['colors'])))))]:
        n,d=map(pol,e['R'])
        a=out[c]=pack(n,d,F)
        log(c,'compact',[float(Q(u)) for u in a['compact']],'infty',float(Q(a['infinity'])),'finite',a['finite_pole_pairs'],'G',[len(i)-1 for i in a['G']])
    return out
if __name__=='__main__':
    data=json.loads((root/'results/v8trace.json').read_text())
    (root/'results/v8hermite.json').write_text(json.dumps(run(data),indent=1)+'\n')
