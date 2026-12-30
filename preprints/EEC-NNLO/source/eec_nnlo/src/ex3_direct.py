"""Validation only. Tanh-sinh quadrature on the angularly integrated kernel.
No rho or p transport, no partial fractions in either of the outer variables.
"""
from ex3_basis import *
import mpmath as mp

def nodes(h,tmax,bits):
    scale=2**bits
    with mp.workprec(bits+16):
        h=mp.mpf(h)
        N=int(mp.mpf(tmax)/h)
        for k in range(-N,N+1):
            y=h*k
            x=1/(1+mp.exp(-mp.pi*mp.sinh(y)))
            q=fmpq(int(mp.nint(x*scale)),scale)
            weight=h*mp.pi*mp.cosh(y)*x*(1-x)
            yield q,arb(mp.nstr(weight,mp.mp.dps-3))
def fixed_P(V,T,P,Q):
    def eval_(h,t=0):
        # avoid dense conversion
        def poly(f):
            tpoly=f.subs({0:P,1:Q,3:t})
            coeff=[fmpq(0)]*(int(tpoly.degrees()[2])+1)
            for (_,_,i,_),u in tpoly.terms():coeff[i]=u
            return Poly(coeff)
        return poly(h.n),poly(h.d)
    @lru_cache(None)
    def cv(h):return eval_(h)
    def evalrat(t,x):
        a,b=t;return a(x)/b(x)
    def seed(x):
        ans=[]
        for k in V:
            if not k:ans.append(arb(1))
            elif k[0]=='l':ans.append(logarg(evalrat(cv(k[1]),x)))
            else:
                _,b,f=k
                ans.append(primitive(evalrat(cv(b),x),evalrat(cv(f),x),evalrat(cu(f),x)))
        return ans
    @lru_cache(None)
    def cu(f):return eval_(f,1)
    tabs=[[(V.index(k),eval_(v)) for k,v in t.items()] for t in T]
    def val(x):
        v=seed(x)
        return [sum((evalrat(a,x)*v[i] for i,a in tab),arb(0)) for tab in tabs]
    return val
def direct(z,h,tmax='3.4',bits=174):
    z=Q(z)
    T=combine(load());V=list(dict.fromkeys(k for row in T for k in row))
    quad=list(nodes(h,tmax,bits))
    B=L=arb(0);t0=time.time()
    for i,(p,wp) in enumerate(quad):
        q=(1-p)/(1-z*p)
        r=p+q-1
        fixed=fixed_P(V,T,p,q)
        for y,wy in quad:
            s=(1-y)/(1-r*y)
            jac=s**5*p**2*q**3*(1-r)**2/(2*(1-p)*(1-r*y)**2)
            b,c=fixed(y)
            B+=jac*b*wp*wy
            L+=jac*c*wp*wy
        if not i%10:print('row',i,len(quad),time.time()-t0,flush=True)
    return B,L,2*(L-10*B/3)/3
if __name__=='__main__':
    import sys
    fine='--fine' in sys.argv
    precision.dps=95 if fine else 80
    bits=220 if fine else 174
    tmax='3.60' if fine else '3.4'
    out='results/ex3_direct_fine.json' if fine else 'results/ex3_direct.json'
    c=json.loads((ROOT/'results/ex3_cert.json').read_text())['points']['0.5'][0]
    rows=[]
    for h in (('.05',) if fine else ('.18','.12','.08')):
        B,L,X=direct('1/2',h,tmax,bits)
        row={'step':h,'B':str(B),'log_integral':str(L),'C':str(X),
             'B_minus_GPL':str(B-arb(c['B']['real_center'])),'C_minus_GPL':str(X-arb(c['C']['real_center']))}
        print(row,flush=True);rows.append(row)
        (ROOT/out).write_text(json.dumps({'method':f'tanh-sinh, tmax={tmax}, {bits}-bit dyadic nodes. Arb radii exclude quadrature and node truncation.','points':rows},indent=2)+'\n')
