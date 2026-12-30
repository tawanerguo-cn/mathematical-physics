"""Ordered EEC for dz, a=alpha_s/(2*pi), massless vector current."""
import mpmath as m

def stripped(z):
    z=m.mpf(z)
    if not 0<z<1: raise ValueError("open interval only")
    with m.extradps(10+int(-4*m.log10(z))):
        f=(3-2*z)/(2*(1-z)*z**5)*(3*z*(2-3*z)+2*(2*z*z-6*z+3)*m.log1p(-z))
    return +f

def A(z,Nc=3):
    return (Nc**2-1)/m.mpf(2*Nc)*stripped(z)

def pair_raw(z,pp):
    # u=1-t, l=1-zt; factored complements avoid loss of mantissa at t~0,1
    z=m.mpf(z)
    def f(t):
        u=1-t; l=1-z*t; y=u/l
        xbar=y if pp else u*(1-z*t)/l + t*(1-z)/l
        den2=t*(1-z)/l if pp else z*t*u/l
        return (t*t+xbar*xbar)/(u*den2)*(t*y)**2/(2*l)
    return m.quad(f,[0,.5,1])

def regression():
    import json
    with m.workdps(62):
        results=[]
        for s in ['1e-15','.01','.05','.1','.25','.5','.75','.9','.95','.99','0.9999999']:
            z=m.mpf(s); pp=pair_raw(z,True); pg=pair_raw(z,False)
            v=stripped(z); residual=abs((pp+2*pg)/v-1)
            assert residual<m.mpf('1e-50'), (s,residual)
            results.append(dict(z=s,pp=m.nstr(pp,48),pg=m.nstr(pg,48),A_CF=m.nstr(v,48),rel=m.nstr(residual,6)))
        assert abs(stripped('.5')-64*(m.mpf('.75')-m.log(2)))<m.mpf('1e-59')
        assert abs(stripped('1e-40')*m.mpf('1e-40')-m.mpf('.75'))<m.mpf('2e-40')
        with open('results/lo.json','w') as f:json.dump(results,f,indent=2)
        print('LO passed',max(float(r['rel']) for r in results))
if __name__=='__main__':regression()
