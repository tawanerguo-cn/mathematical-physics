"""Pointwise reference to independent Fortran and numerical periodic checks of analytic azimuth."""
from v20virt_reg import *
from v20virt_check import run,mp
from v20sing_fphi import triangle
def reference(D,mu,rr,scale,ch,table,delta='1/100',power=4,aux=0,N=160):
    # Nothing is factored into poles here. Evaluate rational functions
    # directly on the original circle, including the common regulator.
    p,q=regulator(D,delta,power,aux)
    tri=triangle(D[ch][0],D[name(set('1234')-set(ch))][0])['i3m']
    def val(X):
        def poly(P):
            a=R(0)
            for u in P.coeffs()[::-1]:a=X*a+u
            return a
        @lru_cache(None)
        def f(k):
            if k==const:return R(1)
            if k==('z2',):return R(2).zeta()
            if k==('i3m',):return tri
            if k[0]=='L':return poly(D[k[1]]).log()
            if k[0]=='P':return f(('L',k[1]))*f(('L',k[2]))
            assert k[0]=='D'
            return direct_li(1-poly(D[k[1]])/poly(D[k[2]]))
        r=poly(p)/poly(q)
        return [r*sum((poly(a)/poly(b)*f(k)for k,F in row.items()for a,b in F.v.values()),R(0))for row in table]
    s=R(rr).sqrt()
    return [sum(g,R(0))/N/R(scale).sqrt()for g in zip(*(val(R(mu)+s*(R(2*i+1)/(2*N)).cos_pi())for i in range(N)))]
def verify():
    mp.dps=60
    t=[['.14','.19','.18','.21','.12','.16'],['.26','.07','.15','.18','.17','.17'],['.13','.131','.263','.144','.145','.187']]
    y=run([list(map(mp.mpf,r))for r in t])
    hardchecks=[]
    for s,u in zip(t,y):
        values=hard(s)
        err=max(abs(mp.mpf(v.mid().str(43,radius=False))-w)/(1+abs(w))for v,w in zip(values,u))
        hardchecks.append(dict(point=s,max_scaled=float(err)))
        print(hardchecks[-1],flush=True)
        assert err<1.e-25
    ctx.dps=80
    checks=[]
    for ch,params in [('12',('.37','.61','.29','.49')),('13',('.5','.4','.18','.71')),('14',('.37','.61','.29','.49'))]:
        D,mu,rr,W,s=setup(ch,*params)
        p,q=regulator(D,'1/100',1)
        roots=len([1 for z,m in q.complex_roots()if z.imag!=0])
        tab=rational(D,ch,W)
        for cut,e,a in [(0,4,0),('1/100',4,0)]:
            st=time.monotonic()
            vals,m,cap=integrate(D,mu,rr,s,ch,tab,cut,e,a)
            ref=reference(D,mu,rr,s,ch,tab,cut,e,a)
            err=max(float(abs(x-y)/(1+abs(x)))for x,y in zip(vals,ref))
            print(ch,cut,err,round(time.monotonic()-st,1),flush=True)
            assert err<1.e-8,(vals,ref)
            checks.append(dict(chart=ch,params=params,cut=cut,power=e,aux=a,complex_roots=roots if cut else 0,
                N=160,cap=cap,values=[x.str(30)for x in vals],scaled=err))
    return dict(hard=hardchecks,circles=checks)
if __name__=='__main__':
    c=verify()
    (root/'results/v20virt_az.json').write_text(json.dumps(c,indent=1)+'\n',encoding='utf8')
