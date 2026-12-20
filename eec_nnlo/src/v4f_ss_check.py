"""Check the SS GPL result against direct azimuth + radial moments and the CDR quadrature."""
import mpmath as mp
import sympy as s
import json
from v4f_ss import angular,r,z,L,N,D,Q,OUT,closed
from v4f_run import RES,GRID
from functools import lru_cache
@lru_cache(None)
def kernels():
    p,q=angular()
    return s.lambdify((r,z,L,N,D,Q),[v.nth(n-1) for v in (p,q) for n in range(2,7)],'mpmath',cse=True)
def radial_quad(x):
    z=mp.mpf(x)
    fn=kernels()
    def evaluate(h):
        ds=z*(1-h*h)
        if not ds:return mp.mpf(0)
        r=mp.sqrt(1-ds)
        w=ds/(1+r)**2
        l=-mp.log(w); u=mp.log1p(-w)
        values=fn(r,z,l,u,mp.polylog(2,w),mp.zeta(2))
        val=0
        if w<mp.mpf('.01'):
            # Stable small-w series for (-N - sum_{j=1}^n w^j/j)/w^n
            rem=mp.fsum(w**j/(6+j) for j in range(1,mp.mp.dps//2+6))
            g={6:-u-rem}
            for n in range(5,1,-1):
                rem=w*(rem+mp.mpf(1)/(n+1));g[n]=-u-rem
        else:
            g={n:-u+(u+mp.fsum(w**i/i for i in range(1,n+1)))/w**n for n in range(2,7)}
        for n in range(2,7):
            v=2*l+mp.mpf(4)/n+mp.harmonic(n)+g[n]+mp.log(z/(1-z))
            val+=(values[n-2]*v+values[n+3])*(2/(1+r))**n/n
        return val*ds/(8*z**2)
    return mp.quad(evaluate,[0,mp.mpf('.5'),1])
def boundary():
    rows=json.loads(OUT.read_text())
    f={k:s.sympify(d['f']) for k,d in rows.items()}
    N=(r-1)/2-3*(r-1)**2/8
    def at(p):return s.factor(s.cancel(p).subs(r,1))
    F0=at(f['1']+N*f['N'])
    F1=at(f['L']+N*f['LN'])
    F2=at(f['LL'])
    Fq=at(f['Q'])
    assert s.cancel(F0-(1044*z-2077)/(360*z**4))==0
    assert s.cancel(F1-(289*z-1528)/(450*z**4))==0
    assert s.cancel(F2+(2*z+11)/(12*z**4))==0
    assert s.cancel(Fq+(2*z+11)/(15*z**4))==0
    assert s.cancel(s.sympify(rows['1']['coef'][2])-z*F1)==0
    assert s.cancel(s.sympify(rows['L']['coef'][2])-2*z*F2)==0
    return list(map(str,(F0,F1,F2,Fq)))
def main():
    obj={'endpoint_f':boundary(),'order':['T_SS(0)','T_SS(1)','V_SS(-1)','V_SS(0)'],
         'dps':40,'radial_dps':33,'points':{}}
    mp.mp.dps=40
    ref=json.loads((RES/'v4f_bare.json').read_text())['runs'][-1]['direct']
    for name in GRID:
        result=closed(name)
        with mp.workdps(33):raw=radial_quad(name)
        dev=abs(result[1]-raw)
        quad=list(map(mp.mpf,ref[name]['SS']))
        err=max(abs(v-quad[i]) for i,v in zip((1,2,4,5),result))
        obj['points'][name]={'gpl':list(map(str,result)),'raw_radial_t1':str(raw),
             'radial_abs_dev':str(dev),'quad_max_abs_dev':str(err)}
        print(name,mp.nstr(dev,5),mp.nstr(err,5),flush=True)
    (RES/'v4f_ss_check.json').write_text(json.dumps(obj,indent=2)+'\n')
if __name__=='__main__':main()
