"""Check S1 second-collinear radial integrals including the soft endpoint branch."""
from v14weld import mp,root,json,parts,np
from scipy.special import roots_legendre
def analytic(b,h,r,c,d,inside=False,cut=False,strict=False):
    H=h*r
    R=mp.pi*b/mp.sinpi(b)
    if inside:
        assert not cut
        return c/2+b*d+strict*c*R/4
    if not cut:return c*H**b+b*d+strict*c*R*H**b/3
    def A(j):return mp.hyp2f1(j*b,1+b,3+b,-h)
    def B(a,j):return mp.hyp2f1(j*b,a*b,1+a*b,-h)
    return (c*H**b+b*d)*A(1)+H**b*((2*c+b*d)*(B(1,2)-A(2))/2+c*R*(A(3)-(1-strict)*B(2,3))/3)
def direct(b,h,r,c,d,inside=False,cut=False,strict=False):
    # Native measure u^(b-1) du y^(b-1) dy H^b. Perform both raw integrations.
    x,w=roots_legendre(56)
    W=w[:,None]*w[None,:]/4
    v=((x[:,None]+1)/2)**(1/b)
    upper=1/(1+h*v) if cut else 1
    u=upper*((x[None,:]+1)/2)**(1/b)
    H=u if inside else r*h
    y=u*v
    R=np.pi*b/np.sin(np.pi*b)
    raw=2*c/b+d-(1-strict)*2*c*R*y**b/b
    Z=c/b**2+d*H**(-b)/b-((2*c/b+d)*u**b/b-c*R*u**(2*b)/b**2)
    shape=(1+b)*(2+b)*v*(1-v)*u**(-b)
    return np.sum(W*b*upper**b*u**b*H**b*(raw+Z*shape))
def finite(h,r,c,d):
    def strip(v):
        L=mp.log1p(h*v)
        return ((2*c*mp.log(v)-d)*L-c*L**2)/v-2*(1-v)*(c*(L**3/3+mp.zeta(2)*L)+d*(L**2/2-mp.log(h*r)*L))
    return mp.quad(strip,[0,1])
def run():
    mp.dps=50
    rows=[]
    for h,r in [(mp.mpf('.29'),mp.mpf('.61')),(mp.mpf('.87'),mp.mpf('.17'))]:
        for i,c in enumerate([1,1,0]):
            errors=[]
            for b in [mp.mpf('.5'),mp.mpf(1)/3]:
                d=parts(b)[i]
                for inside,cut in [(1,0),(0,1),(0,0)]:
                    for strict in [0,1]:
                        exact=analytic(b,h,r,c,d,inside,cut,strict)
                        value=direct(float(b),float(h),float(r),c,float(d),inside,cut,strict)
                        errors.append(float(abs(value-exact)))
            def shift(b):
                d=parts(b)[i]
                return analytic(b,h,r,c,d,cut=True)-analytic(b,h,r,c,d)
            N=24;R=mp.mpf('.013')
            t=[R*mp.expjpi(2*mp.mpf(j)/N) for j in range(N)]
            a=[shift(b) for b in t]
            coeff=[mp.fsum(k/v**j for v,k in zip(t,a))/N for j in range(4)]
            value=finite(h,r,c,[mp.mpf(-3)/2,mp.mpf(-11)/6,mp.mpf(2)/3][i])
            rows.append(dict(h=float(h),r=float(r),channel=i,gauss=max(errors),strip=float(value),cauchy_error=float(max(map(abs,coeff[:3]+[coeff[3]-value])))))
    return rows
if __name__=='__main__':
    rows=run()
    print(max(x['gauss'] for x in rows),max(x['cauchy_error'] for x in rows))
    (root/'results/v14radial.json').write_text(json.dumps(dict(scope='b^3 times nested S1 integrals, strict and native. Strip is b^0 after dividing by b^3.',rows=rows),indent=1)+'\n')
