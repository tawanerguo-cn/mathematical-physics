"""Evaluation via finite radial GPL / 739-state outer dlog connection.
Use increasing N and dps. arb radii exclude series truncation.
"""
from si3radialcheck import gpl,table,ROOT
from flint import arb,arb_poly,arb_series,ctx
from functools import lru_cache
from math import factorial,prod
from mpmath import mp
import sys,json,time
@lru_cache(None)
def state():
    d=json.loads((ROOT/'results/si3connect.json').read_text())
    return d['basis'],d['connection'],d['coeff_order_poles']
def start(z,p,n):
    q=(1-p)/(1-z*p);m=z*p*q
    c=[arb(0),arb(1),1/m,1/p,1/q,1/(z*p),1/(z*q)]
    L=dict(p=p.log(),q=q.log(),m=m.log(),c=(1-z).log())
    S=state()[0]
    G=gpl({tuple(w) for w,s in S},c,n)
    return [G[tuple(w)]*prod(L[a] for a in s) for w,s in S]
def solve(z,N=90,dps=66,trace=False,hermite=None):
    S,T,C=state()
    ctx.dps=dps
    ctx.cap=N+1
    z=arb(str(z));zero=arb(0);one=arb(1)
    if not zero<z<one:raise ValueError('z outside open interval')
    k=1/(1+(1-z).sqrt())
    h=2*z/(1+z+((1-z)*(1+3*z)).sqrt())
    @lru_cache(None)
    def zpow(i):return z**i
    def poly(g):
        d=[zero]*(1+max(i for a,b,i,j in g))
        for a,b,i,j in g:d[i]+=zpow(j)*a/b
        return arb_poly(d)
    C0=[(i,d,poly(g),poly(l)) for (i,*d),(w,s,(g,l)) in zip(C,table())]
    B0=[]
    if hermite is not None:
        h0=hermite
        assert 0 in z-arb(h0['z'])
        P=arb_poly([0,1])
        F=[P,P-1,z*P-1,z*P*P-2*z*P+1,z*P*P-2*P+1,z*P*P-(z+1)*P+z,z*z*P*P-(z+1)*P+1]
        def vec(a):return arb_poly([arb(t) for t in a])
        C0=[(i,[int(j==k) for j in range(7)],vec(a),F[k]) for i,k,a in h0['simple']]
        B0=[(i,vec(a),vec(b)) for i,a,b in h0['boundary']]
    def transfer(e,r,values,pole=-1):
        # expansion variable t=(p-e)/r, t=1 means e+r
        base=arb_poly([e,r])
        factors=[base,base-1,z*base-1,z*base*base-2*z*base+1,
          z*base*base-2*base+1,z*base*base-(z+1)*base+z,z*z*base*base-(z+1)*base+1]
        logs=[]
        for i,f in enumerate(factors):
            m=int(i==pole)
            if m:assert 0 in f[0]
            a=f.right_shift(m)
            b=arb_series(a.derivative().left_shift(1))/arb_series(a)
            logs.append(arb_poly(b.coeffs())+m)
        Y=[];out=[]
        for i,links in enumerate(T):
            deg=0 if pole<0 else max([0]+[len(Y[j])-1+(f==pole) for j,f,a,b in links])
            rhs=[arb_poly([]) for _ in range(deg+1)]
            for j,f,a,b in links:
                l=logs[f]*(one*a/b)
                for t,v in enumerate(Y[j]):
                    rhs[t]+=l*v
            row=[None]*(deg+1)
            for t in range(deg,-1,-1):
                y=rhs[t].coeffs()[:N+1]
                y.extend([zero]*(N+1-len(y)))
                z0=zero if t==0 else rhs[t-1][0]/t
                if t<deg:
                    y=[z0]+[(y[n]-(t+1)*last[n])/n for n in range(1,N+1)]
                else:y=[z0]+[y[n]/n for n in range(1,N+1)]
                if t==0:
                    y[0]=values[i]-sum(y) if pole>=0 else values[i]
                    out.append(y[0] if pole>=0 else sum(y))
                last=y
                row[t]=arb_poly(y)
            Y.append(row)
        # Matching the GPL on each disk, take regularized log moments.
        sums={}
        for i,d,g,l in C0:
            m=d[pole] if pole>=0 else 0
            den=l(base)
            if m:assert all(0 in den[j] for j in range(m))
            ratio=arb_poly((arb_series(g(base))/arb_series(den.right_shift(m))).coeffs())
            for t,y in enumerate(Y[i]):
                key=(m,t)
                sums[key]=sums.get(key,arb_poly([]))+ratio*y
        val=zero
        for (m,t),a in sums.items():
            val+=sum(v/(j+1-m)**(t+1) for j,v in enumerate(a.coeffs()[:N+1]) if j+1!=m)*((-1)**t*factorial(t))
        boundary=zero
        for i,g,l in B0:
            shifted=l(base)
            j=0
            while 0 in shifted[j]:
                j+=1
                assert j<=shifted.degree()
            lo=(arb_series(g(base))*arb_series(Y[i][0])/arb_series(shifted.right_shift(j)))[j]
            hi=g(e+r)/l(e+r)*(values[i] if pole>=0 else out[i])
            boundary+=hi-lo
        if trace:print('step' ,str(e)[:8],str(r)[:8],pole,r*val,flush=True)
        return out,r*val+boundary
    def part(a,b,f,g):
        # Exterior poles lie at or beyond 0 and 1, or Re p >= 1.
        mid=(a+b)/2
        centers=[(a,mid-a,f),(b,mid-b,g)]
        points=[zero,h,k]
        # Start at midpoint with the exact radial GPL data.
        initial=start(z,mid,N)
        answer=zero
        for e,r,l in centers:
            distance=min(abs(float(a-e)) for a in points if abs(float(a-e))>1e-100)
            d=r;v=initial;A=zero
            while abs(float(d))>.500001*distance:
                v,q=transfer(e+d,-d/2,v)
                d/=2
                A+=q
            _,q=transfer(e,d,v,l)
            answer+=(q-A)*(1 if r>0 else -1)
        return answer
    return part(zero,h,0,5)+part(h,k,5,4)
if __name__=='__main__':
    start0=time.time()
    print(solve(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),True))
    print('seconds',time.time()-start0)
