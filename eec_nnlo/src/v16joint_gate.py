"""Replace the single-leg CS orientation globally. k H^b and colour stripped.
Result is the integral for the BOTH x endpoints of D together."""
from mpmath import mp
def shift(a,b,n=60):
    if b==0:return mp.zeta(2)-2*mp.polylog(2,a)
    v=(mp.pi*b/mp.sinpi(b)-1)*a**(2*b)/b**2
    L=1/b;B=mp.beta(b,1+b);p=mp.one;d=mp.one
    for j in range(1,n+1):
        L=(2**j+j*L)/(j+b)
        p*=a*(j-1-2*b)/j;d*=a*(j-1-b)/j
        v+=2*a**b*(B*p*j/(j-b)/(j+b)-a**b*d*L/(j+2*b))
    return v
def direct(a,b):
    def kernel(r):
        lo=a*(1+r);hi=min(mp.one,lo/r)
        u=mp.betainc(2*b,1+b,lo,hi) if b else mp.log(hi/lo)
        return 2*r**b*u/(1+r)**(1+2*b)
    return mp.quad(kernel,[0,a/(1-a),1])
def verify():
    mp.dps=32
    for x in ['.001','.166666666666666666']:
        for y in ['0','.081','.21','.46']:
            a=mp.mpf(x);b=mp.mpf(y)
            d=abs(direct(a,b)-shift(a,b))
            print(x,y,d)
            assert d<mp.mpf('1e-24')
if __name__=='__main__':verify()
