"""Single positive-torus RR integrand per denominator, no sector sum.
Exact discrete scaling subtractions followed by analytic y and optional z integration.
b=-epsilon. Includes the external polynomial and all source derivatives.
"""
from v17face import *
from v16group_cover import parents
from v15kernel import val,mp
from scipy.special import roots_jacobi
from v16local import contour
def plan(d):
    steps=[]
    for v,u,s in zip(d['rays'],d['lower'],d['slope']):
        if u<=0:
            assert v[2]==0 and s>0
            for l in range(u,1):steps.append((tuple(v[:2]+v[3:]),l,s))
    return steps
def bank():
    return {tuple(d['masks']):d for d in json.load(open(root/'results/v16atlas.json'))}
@lru_cache(None)
def moment_extra(compressed):
    return {tuple(e):(C if compressed else R) for e,n,R,C in json.load(open(root/'results/v17momentfan.json'))}
def moment_plan(d,compressed):
    steps=plan(d)
    for v,l,s in moment_extra(compressed)[tuple(d['masks'])]:
        assert l==0 and s>0
        w=tuple(v[:2]+v[3:-1])
        assert any(w)
        steps.append((w,l,s))
    return steps
def compile_kernel(d,trace):
    ext=d['masks'];n=len(set(ext))+3
    basis=[1,1]+[ext.count(i)for i in sorted(set(ext))]
    zero=(0,)*10
    data=defaultdict(list)
    for j,f in enumerate(factors(ext)[2:]):
        for m,c in f.terms():
            m=tuple(map(int,m));k=m[n:-1]
            assert m[2]in (0,1) and m[-1]in (0,1)
            if m[2] and not m[-1]:continue
            assert not m[-1] or m[2]
            data[j,k].append((m[:2]+m[3:n],m[-1],c))
    # If V(0)=0, combine the T and V-T monomials exactly BEFORE integrating.
    component=1
    for _ in range(5):
        for mask in ext:
            if mask&component:component|=mask
    separated=not component&2
    if separated:
        for key,terms in data.items():
            if not key[0]:continue
            v=Counter()
            for m,l,c in terms:v[m]+=c
            data[key]=[(m,l,c)for m,l,c in terms if not l]+[(m,1,c)for m,c in v.items()if c]
    keys=sorted(k for k in data if k[1]!=zero)
    @lru_cache(None)
    def parts(m,j=0):
        if not any(m):return [()]
        out=[]
        for i in range(j,len(keys)):
            a=keys[i][1]
            if all(x>=y for x,y in zip(m,a)):
                out.extend((keys[i],)+F for F in parts(tuple(x-y for x,y in zip(m,a)),i))
        return out
    rows=[]
    for p,N in trace:
        for m,c in N.terms():
            m=tuple(map(int,m))
            for F in parts(m):
                i=sum(k==0 for k,_ in F)
                w=val(c)*(-1)**(p+sum(m))*prod(factorial(t)for t in m)/prod(factorial(t)for t in Counter(F).values())
                rows.append((p,F,i,len(F)-i,w))
    def at(x):
        assert len(x)==n-1 and min(x)>0
        @lru_cache(None)
        def mon(m):return mp.fprod(t**k for t,k in zip(x,m) if k)
        @lru_cache(None)
        def poly(k):
            v=[mp.zero,mp.zero]
            for m,l,c in data[k]:v[l]+=val(c)*mon(m)
            return v
        D=poly((0,zero))[0];T,W=poly((1,zero));H=mp.one if separated else -W/T
        if separated:assert not W
        assert D>0 and T>0 and H<=1+mp.eps*100
        A=Counter()
        for p,F,i,j,w in rows:
            u=[w/D**i/T**j]
            for k in F:
                a,b=poly(k)
                if k[0]==0:u=[a*r for r in u]
                else:u=[a*r+b*t for r,t in zip(u+[0],[0]+u)]
            for l,r in enumerate(u):
                if r:A[p,i,j,l]+=r
        R=1+x[0]+x[1]
        scale=mon(tuple(basis))*D**2/R/T**3/prod(factorial(i-1)for i in basis[2:])
        log=mp.log(x[0]*x[1]*D/R**3/T**2)
        def value(b,z=None,quad=0):
            h=1+b;eta=2*h+1
            B=Counter()
            for (p,i,j,l),w in A.items():
                B[l if separated else j,l]+=w*b**p*mp.fprod(2+b-t for t in range(i))*mp.fprod(-eta-t for t in range(j))
            if quad:
                # Independent positive-b check, Jacobi integration of both Euler factors.
                def rule(a,c):
                    t,w=roots_jacobi(quad,float(c-1),float(a-1))
                    return (t+1)/2,w/2**float(a+c-1)
                u,v=rule(eta,4*h-1)
                if z is None:
                    t,w=rule(h+1,h+1);arg=u[:,None]*t[None,:];wt=6*v[:,None]*w[None,:]
                else:arg=u*float(z);wt=v*float((z*(1-z))**b)
                integral=sum(q*np.sum(wt*arg**l/(1-float(H)*arg)**float(eta+j))for (j,l),q in B.items())
            else:
                def angular(j,l):
                    a=mp.beta(eta+l,4*h-1)
                    if z is None and separated:
                        from v18rv import unit
                        return 6*unit(h,j,l)
                    if z is None:
                        return 6*a*mp.beta(h+1+l,h+1)*mp.hyper([eta+j,eta+l,h+1+l],[6*h+l,2*h+2+l],H)
                    return a*(z*(1-z))**b*z**l*mp.hyp2f1(eta+j,eta+l,6*h+l,H*z)
                integral=mp.fsum(q*angular(j,l)for (j,l),q in B.items())
            norm=mp.exp(-3*mp.euler*b)*mp.gamma(eta)/(2*h*mp.gamma(h)*mp.gamma(4*h-1))
            return norm*scale*mp.exp(b*log)*integral
        return value
    return at
def subtracted(d,trace,x,ratio=2,moment=False,compressed=True):
    steps=moment_plan(d,compressed) if moment else plan(d)
    a=mp.mpf(ratio);n=len(x);kernel=compile_kernel(d,trace)
    table={}
    for bit in product((0,1),repeat=len(steps)):
        v=[0]*n;l=s=0
        for use,(w,u,h)in zip(bit,steps):
            if use:v=[i+j for i,j in zip(v,w)];l+=u;s+=h
        key=tuple(v)
        if key not in table:table[key]=(kernel([u*a**i for i,u in zip(v,x)]),Counter())
        table[key][1][s]+=(-1)**sum(bit)*a**(-l)
    def value(b,z=None,quad=0):
        assert moment==(z is None)
        t=mp.fsum(f(b,z,quad)*mp.fsum(c*a**(-b*k)for k,c in q.items())for f,q in table.values())
        return t/mp.fprod(-mp.expm1(-(l+b*s)*mp.log(a)) for w,l,s in steps)
    return value
def run():
    mp.dps=45
    tables=[json.load(open(root/'results/v16all.json')),list(bank().values())]
    stats=[]
    for j,data in enumerate(tables):
        h=Counter()
        for d in data:
            p=plan(d);assert len(p)==d['need']
            h[len(p),sum(l==0 for w,l,s in p)]+=1
        stats.append(dict(moment_shifts=sum(2**len(moment_plan(d,j))for d in data),shapes=len(data),shifts=sum(2**len(plan(d))for d in data),orders={str(k):v for k,v in h.items()}))
    D=bank();T=defaultdict(list)
    for c,k,e,N in parents():T[c,e].append((k,N))
    samples=[]
    for col,endpoint in [(c,False)for c in sorted({c for c,e in T})]+[('FFf',True)]:
        choices=[e for c,e in T if c==col and D[e]['need']in [2,3] and len(set(e))>=4 and min(k for k,N in T[c,e])==0]
        e=min(choices,key=lambda e:(min(D[e]['lower']),sum(len(p)for k,p in T[col,e]),e))
        if endpoint:e=(3,3,7,7,15,23)
        d=D[e];x=[mp.mpf(2*i+2)/(2*i+5)for i in range(len(set(e))+2)]
        for z in ([None]if endpoint else [mp.mpf('.5'),None]):
            f=subtracted(d,T[col,e],x,moment=z is None)
            pole=sum(l==0 for v,l,s in (moment_plan(d,True)if z is None else plan(d)))
            b=mp.mpf('.17')
            w=f(b,z);q=f(b,z,52);err=abs(w-q)/(1+abs(w))
            assert err<1e-10,(w,q,err)
            a=contour(lambda b:f(b,z),16,'.018',pole)
            c=contour(lambda b:f(b,z),24,'.011',pole)
            dev=max(abs(i-j)/(1+abs(j))for i,j in zip(a,c))
            print(col,e,z,mp.nstr(err,4),mp.nstr(dev,4),mp.nstr(c,6),flush=True)
            assert dev<1e-13
            samples.append(dict(color=col,masks=e,z=str(z)if z else 'C_moment',power=-pole,Laurent=list(map(str,c)),circle=float(dev),jacobi=float(err)))
    (root/'results/v17global.json').write_text(json.dumps(dict(scope='Local kernel in remaining dlog variables. y or y,z fully integrated, not full RR.',stats=stats,samples=samples),indent=1)+'\n')
if __name__=='__main__':run()
