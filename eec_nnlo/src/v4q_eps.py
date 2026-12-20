"""Higher Laurent coefficients via finite-dimensional masters in toric sectors."""
from functools import lru_cache
from itertools import combinations
from math import prod
from collections import defaultdict
import json,time
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from mpmath import mp
from v4q_ibp import ROOT,F,Reduction
from v4q_finite import saved,decode,Evaluation,rat

def edges(key,mass):
    if len(key)==4:
        return 3,[(i,j,mass[k]) for (i,j),k in zip(combinations(range(3),2),key[1:])]
    return len(key)-1,[(i,j,mass[a^b]) for (i,a),(j,b) in combinations(enumerate(key[1:]),2) if mass[a^b]]
def sectors(n,links,reverse=False):
    """Ordered x_h largest, then z_r largest among its graph neighbors.
    At most one residual edge can avoid these neighbors. Blow it up explicitly.
    """
    for h in range(n):
        adj=[i+j-h for i,j,v in links if h in (i,j)]
        other=[i for i in range(n) if i!=h and i not in adj]
        assert len(other)<=2 and adj
        if reverse:other=other[::-1]
        for r in adj:
            a=np.eye(n,dtype=int)
            a[h,h]=0
            for j in adj:
                if j!=r:a[j,r]=1
            if len(other)<2 or not any(i in other and j in other for i,j,v in links):
                group=[a]
            else:
                u,v=other
                group=[]
                # u<=r, r<=u and v<=r/u, and r<=uv.
                for ops in [[(u,r)],[(r,u),(v,r)],[(r,u),(r,v)]]:
                    b=a.copy()
                    for x,y in ops:b[:,y]+=b[:,x]
                    group.append(b)
            for b in group:
                e=np.delete(b,h,1)
                assert abs(round(np.linalg.det(np.delete(e,h,0))))==1
                ff=np.stack([e[i]+e[j] for i,j,v in links])
                low=ff.min(axis=0)
                assert any(np.array_equal(g,low) for g in ff)
                alpha=2 if n==5 else 1
                powers=e.sum(axis=0)-1-alpha*low
                assert min(powers)>=0
                yield e,ff-low,powers,low

@lru_cache(None)
def rule(N,pow,m,scale,eps=None):
    """Interpolatory log weights at shifted Gauss-Legendre nodes, through order 2.
    Independent fixed-eps path uses Gauss-Jacobi.
    """
    a=int(pow);b=-int(m)
    if eps is not None:
        p=a+b*eps
        y,w=roots_jacobi(N,0,p)
        x=(y+1)/2
        w=w/2**(1+p)
        u=v=np.zeros(N)
    else:
        y,w=roots_legendre(N)
        x=(y+1)/2
        w=w/2
        # L_r(a+h)=int_0^1 t^(a+h) P_r(2t-1)dt
        # L_(r+1)/L_r=(a+h-r)/(a+h+r+2)
        z0=1./(a+1);z1=-z0*z0;z2=z0**3
        P=np.zeros(N);R=np.ones(N);u=np.zeros(N);v=np.zeros(N)
        for r in range(N):
            u+=R*((2*r+1)*z1)
            v+=R*((2*r+1)*z2)
            g=a+r+2
            t0=(a-r)*z0/g
            t1=((a-r)*z1+z0-t0)/g
            t2=((a-r)*z2+z1-t1)/g
            z0,z1,z2=t0,t1,t2
            P,R=R,((2*r+1)*y*R-r*P)/(r+1)
        w=w*x**a
        u=u*b/x**a;v=v*b*b/x**a
    den=1-(1-scale)*x
    c=scale/den
    ww=w*c**(a+1)/den
    if eps is None:
        shift=b*np.log(c)
        return c*x,ww,u+shift,v-u*u/2
    return c*x,ww*c**(b*eps),u,v

def integrate(key,mass,N=16,scale=.37,eps=None,reverse=False):
    n,links=edges(key,mass)
    alpha=2 if n==5 else 1
    beta=n-2*alpha
    sums=[]
    for e,f,p,q in sectors(n,links,reverse):
        a=[rule(N,k,m,scale,eps) for k,m in zip(p,q)]
        xs,ws,us,vs=[tuple(np.reshape(u,[1]*j+[-1]+[1]*(n-2-j)) for j,u in enumerate(seq))
                    for seq in zip(*a)]
        def mon(r):return prod(x if t==1 else x**t for x,t in zip(xs,r) if t)
        U=sum(mon(w) for w in e)
        V=sum(c*mon(w) for w,(_,_,c) in zip(f,links))
        W=prod(ws)/(V**alpha*U**beta)
        h=2*np.log(U)-np.log(V)
        if eps is None:
            g=h+sum(us)
            sums.append((W.sum(),(W*g).sum(),(W*(g*g/2+sum(vs))).sum()))
        else:sums.append((W*np.exp(eps*h)).sum())
    return np.sum(sums,axis=0)

def objects(idx):
    src={ch:saved(ch)[idx] for ch in 'qg'}
    src['s']=json.loads((ROOT/'results/v4test_box.json').read_text())['points'][idx]
    S=tuple(map(F,src['q']['S']))
    assert tuple(map(F,src['s']['s']))==S
    r=Reduction(S)
    return r,{ch:{c:decode(t) for c,t in entry['basis'].items()} for ch,entry in src.items()}
def counts(i=1):
    r,chs=objects(i)
    keys={k for tab in chs.values() for t in tab.values() for k in t if len(k)>2}
    return r,sorted(keys)

def bubble(s):
    # exp(gamma*eps) Re r_Gamma (-s)^-eps / [eps (1-2eps)] through eps^3.
    z=[mp.zero,2-mp.log(s)]
    for n in range(2,5):
        z.append((mp.zeta(n)*((-1)**n+2-2**n-(2*(2**n-1) if n%2==0 else 0))+2**n)/n)
    out=[mp.one]
    for n in range(1,5):out.append(mp.fsum(i*z[i]*out[n-i] for i in range(1,n+1))/n)
    return {i-1:y for i,y in enumerate(out)}
def coefficient(a,b):
    d=0 if b[0] else 1
    assert b[d]
    u=[]
    for i in range(4+d):
        u.append((a[i]-sum(u[k]*b[d+i-k] for k in range(i)))/b[d])
    return {j-d:rat(v) for j,v in enumerate(u) if v}
def master(r,k,vals):
    if len(k)==2:return bubble(rat(r.mass[k[1]]))
    j0,j1,j2=[mp.mpf(t) for t in vals[k]]
    p=int(len(k)==6)
    sign=(-1)**k[0]
    return {0:sign*j0,1:sign*(j1+p*j0),2:sign*(j2+p*j1-5*mp.pi**2*j0/12)}
def assemble(r,tab,vals):
    sums=defaultdict(list)
    for k,(a,b) in tab.items():
        for j,v in master(r,k,vals).items():
            for i,c in coefficient(a,b).items():
                if i+j<=2:sums[i+j].append(c*v)
    return [float(mp.fsum(sums[i])) for i in range(-2,3)]

def independent(e,r,terms,masters):
    # Direct evaluation before Laurent expansion.
    eps=rat(e)
    common=mp.exp(mp.euler*eps)*mp.cospi(eps)*mp.gamma(1+eps)
    vals=[]
    for k,(a,b) in terms.items():
        c=rat(a(e)/b(e))
        if len(k)==2:
            z=mp.gamma(1-eps)**2/mp.gamma(2-2*eps)*rat(r.mass[k[1]])**(-eps)/eps
        else:
            z=(-1)**k[0]*masters[k]
            if len(k)==6:z*=1+eps
        vals.append(c*z)
    return common*mp.fsum(vals)
def check_jacobi(r,chs,mass,values,result,N=19):
    # Symmetric noninteger dimensions, no logarithmic integration rules.
    n=5
    h=F(1,100)
    X=[i for i in range(-n,n+1) if i]
    A=mp.inverse(mp.matrix([[rat(h*i)**j for j in range(2*n)] for i in X]))
    samples={}; raw=defaultdict(list)
    for i in X:
        e=h*i
        val={k:integrate(k,mass,N,.42,float(e),True) for k in values}
        samples[i]=val
        for ch,tab in chs.items():
            for c,t in tab.items():
                raw[ch,c].append(independent(e,r,t,val))
    def laurent(y):return np.array([float(z) for z in (A*mp.matrix(y))][:3])
    checks=[]; errors=[]
    for key,ref in values.items():
        c=laurent([samples[i][key] for i in X])
        err=abs(c-ref)/(1+abs(ref))
        checks.append((key,err.tolist()))
    for (ch,c),y in raw.items():
        target=np.array(result[ch][c]['value'])
        # Subtract only the already verified pole coefficients.
        sub=[val-target[0]/rat(i*h)**2-target[1]/rat(i*h) for i,val in zip(X,y)]
        calc=laurent(sub)
        err=abs(calc-target[2:])/(1+abs(target[2:]))
        errors.append((ch,c,calc.tolist(),err.tolist()))
    worst=max(max(q[-1]) for q in checks); joint=max(max(q[-1]) for q in errors)
    print('Jacobi: masters and total',worst,joint,flush=True)
    assert worst<1.e-7 and joint<5.e-6
    return dict(nodes=N,h=str(h),samples=X,errors=checks,channels=errors)
def batch(idx,settings,verify=True):
    start=time.monotonic()
    r,chs=objects(idx)
    keys=sorted({k for tab in chs.values() for t in tab.values() for k in t if len(k)>2})
    mass={k:float(v) for k,v in r.mass.items()}
    tables=[]
    for N,scale,rev in settings:
        val={k:integrate(k,mass,N,scale,reverse=rev) for k in keys}
        tables.append(val)
        print(idx,'N',N,'seconds',time.monotonic()-start,flush=True)
    values=tables[-1]
    diffs=np.array([abs(val[k]-values[k])/(1+abs(values[k])) for k in keys for val in tables[:-1]])
    rep=dict(S=list(map(str,r.S)),settings=settings,masters=[(k,v.tolist()) for k,v in values.items()],
             master_change=diffs.max(axis=0).tolist(),channels={})
    print('master_change',rep['master_change'],flush=True)
    ev=Evaluation(r)
    for ch,tab in chs.items():
        data={}
        for c,terms in tab.items():
            nums=np.array([assemble(r,terms,x) for x in tables])
            v=nums[-1]
            diff=abs(nums[:-1]-v).max(axis=0)/(1+abs(v))
            exact=ev.finite(terms)
            error=float(abs(v[2]-exact)/(1+abs(exact)))
            assert error<2e-9,(ch,c,error)
            data[c]=dict(value=v.tolist(),change=diff.tolist(),finite_error=error)
            print(ch,c,v[3:],diff[3:],error,flush=True)
        rep['channels'][ch]=data
    if verify:rep['jacobi']=check_jacobi(r,chs,mass,values,rep['channels'])
    return rep

def main():
    mp.dps=50
    settings=[(25,.31,True),(32,.35,False)]
    data=[batch(i,settings,i==1) for i in range(3)]
    (ROOT/'results/v4q_eps.json').write_text(json.dumps(dict(powers=list(range(-2,3)),points=data),indent=2)+'\n')
if __name__=='__main__':main()
