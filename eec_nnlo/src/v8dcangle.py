"""Integrated independent-pair extension, not a contribution to add to a subtracted result."""
from v7energy import root,mp,json
from lo import stripped
def kernel(z,e,check=False):
    h=1-e
    c=mp.exp(mp.euler*e)*mp.gamma(h)/mp.gamma(2*h)
    pref=c*(z*(1-z))**(-e)/(2*mp.beta(h,h))
    def integral(i,j,k):
        a=2*h+i+j+1;b=2*h+i+k+1;d=2*h+1+i+j
        return z**i*(1-z)**j*mp.beta(a,b)*mp.hyp2f1(d,a,a+b,z)
    seq=[(1,-1,-1),(0,1,-1),(0,-1,1),(0,0,0)]
    terms={}
    for R in range(3):
        for l,u in zip(seq,[2,h,h,-2*e]):
            a=l[R:]+l[:R]
            terms[a]=terms.get(a,0)+u
    val=pref*sum(w*integral(*q) for q,w in terms.items())
    if check:
        def fun(y):
            x=(1-y)/(1-z*y)
            s=z*x*y
            p,q=x-s,y-s
            return (x*y)**(2*h)/(1-z*y)*sum(2*i/j/k+h*(j/k+k/j)-2*e for i,j,k in [(s,p,q),(p,q,s),(q,s,p)])
        direct=pref*mp.quad(fun,[0,.5,1])
        assert abs(val-direct)<mp.mpf('1e-35')*(1+abs(val))
    return val
def reg(z,e,area=1):
    h=1-e;c=mp.exp(mp.euler*e)*mp.gamma(h)/mp.gamma(2*h)
    v=kernel(z,e)*c**2*area**(-e)
    q=-4+e*(5-e);g=-4+e*(4+h/(3-2*e));f=e*(2-2/(3-2*e))
    return (v*q*q/4,v*q*g/2,v*q*f/2)
def coefficients(z,n,r):
    # Cauchy, powers -4,...,0
    tab=[(w,reg(z,r*w)) for w in (mp.expjpi(2*mp.mpf(i)/n) for i in range(n))]
    return [[mp.re(mp.fsum(w**(-k)*v[j] for w,v in tab)/(n*r**k)) for k in range(5)] for j in range(3)]
def run():
    mp.dps=49
    out={}
    for s in ['0.01','0.05','0.10','0.25','0.50','0.75','0.90','0.95','0.99']:
        z=mp.mpf(s)
        kernel(z,mp.mpf('-.17'),True)
        base=kernel(z,mp.mpf(0),True)
        assert abs(base-stripped(z))<mp.mpf('1e-34')*(1+base)
        a=coefficients(z,24,mp.mpf('.017'))
        b=coefficients(z,32,mp.mpf('.023'))
        err=max(abs(u-v)/(1+abs(v)) for x,y in zip(a,b) for u,v in zip(x,y))
        print(s,mp.nstr(base,10),mp.nstr(err,5),flush=True)
        assert err<mp.mpf('1e-22')
        assert abs(b[0][0]-4*base)<mp.mpf('1e-29')*(1+base)
        assert abs(b[1][0]-8*base)<mp.mpf('1e-29')*(1+base)
        assert abs(b[2][1]+8*base/3)<mp.mpf('1e-29')*(1+base)
        out[s]=dict(coeffs=[[mp.nstr(v,29) for v in row] for row in b],scaled_change=mp.nstr(err,8))
    return dict(model='unpartitioned homogeneous double collinear extension, eta1=eta2=1, not a full RR coefficient',colors=['FFF','FFA','FFf'],powers=list(range(-4,1)),points=out)
if __name__=='__main__':
    (root/'results/v8dcangle.json').write_text(json.dumps(run(),indent=1)+'\n')
