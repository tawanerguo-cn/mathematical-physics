"""Sector Laurent integrand for arbitrary measured RR parent.
Positive unit cube with ordinary Lebesgue measure. Includes N5, not outside eps weight.
"""
from v16atlas import factors,subdiv,root,Counter,np,json,lru_cache
from v16group_cover import parents
from v15kernel import mp,prod,factorial,val,product
from flint import fmpz_mat
def prepare(d,R,N,z):
    e=d['masks'];V=np.array(d['rays'])[list(R)]
    n=len(R);lower=np.array(d['lower'])[list(R)];slope=np.array(d['slope'])[list(R)]
    basis=np.array([1,1,3]+[e.count(x)for x in sorted(set(e))])
    fac=abs(int(fmpz_mat(V.tolist()).det()))/mp.mpf(prod(factorial(x-1)for x in basis[3:]))
    zero=(0,)*10;P={}
    for i,f in enumerate(factors(e)):
        for m,c in f.terms():
            m=tuple(map(int,m));k=(i,m[n:-1]);v=V@m[:n]
            P.setdefault(k,[]).append((v,val(c)*z**m[-1]))
    low={k:np.min([v for v,t in p],axis=0) for k,p in P.items()}
    norms={k:[(tuple(map(int,v-low[k])),t)for v,t in p]for k,p in P.items()}
    B=[(i,zero)for i in range(4)]
    start=V@basis+sum(a*low[k]for k,a in zip(B,[-1,-3,2,-3]))
    keys=sorted(k for k in P if k[1]!=zero)
    @lru_cache(None)
    def expand(m,a):
        if not any(m):return [()]
        out=[]
        for j in range(a,len(keys)):
            v=keys[j][1]
            if all(x>=y for x,y in zip(m,v)):
                out.extend((keys[j],)+w for w in expand(tuple(x-y for x,y in zip(m,v)),j))
        return out
    rows=[]
    for m,c in N.terms():
        m=tuple(map(int,m))
        for F in expand(m,0):
            a=start-lower+sum((low[k]-low[B[k[0]]]for k in F),np.zeros(n,int))
            assert min(a)>=0
            i=sum(k[0]==2 for k in F);j=len(F)-i
            w=(-1)**sum(m)*val(c)*prod(factorial(t)for t in m)/prod(factorial(t)for t in Counter(F).values())
            rows.append((tuple(map(int,a)),F,w,i,j))
    def mon(x,m):return mp.fprod(t**k for t,k in zip(x,m)if k)
    def germ(x):
        @lru_cache(None)
        def poly(k):return mp.fsum(c*mon(x,m)for m,c in norms[k])
        T,Y,D,K=map(poly,B)
        A=Counter()
        for a,F,w,i,j in rows:
            v=mon(x,a)
            if v:A[i,j]+=w*v*mp.fprod(poly(k)for k in F)/(D**i*K**j)
        return (D**2/(T*Y**3*K**3),mp.log(D/(T**3*Y**4*K**2)),A)
    def point(x,subtract=True):
        assert len(x)==n and all(0<t<1 for t in x)
        S=[]
        for choices in product(*[range(-1,1-int(l)) if l<=0 and subtract else [-1]for l in lower]):
            J=[i for i,c in enumerate(choices)if c>=0]
            p=[mp.zero if i in J else t for i,t in enumerate(x)]
            if 1 not in choices:
                g,L,A=germ(p)
                S.append((choices,g,L,A,None))
            else:S.append((choices,None,None,None,p))
        def evaluate(b):
            h=1+b;eta=2*h+1
            @lru_cache(None)
            def coeff(i,j):
                return mp.fprod(h+1-u for u in range(i))*mp.fprod(-eta-u for u in range(j))
            def value(g,L,A):
                return g*mp.exp(b*L)*mp.fsum(t*coeff(i,j)for (i,j),t in A.items())
            ans=[]
            for orders,g,L,A,p in S:
                if p is not None:
                    v=mp.diff(lambda *args:value(*germ(args)),tuple(p),tuple(max(u,0)for u in orders))
                else:v=value(g,L,A)
                for t,m,l,s in zip(x,orders,lower,slope):
                    a=int(l)+int(s)*b
                    v*=t**(a-1)if m<0 else 1/(a+m)-t**(a+m-1)
                ans.append(v)
            pref=mp.exp(-3*mp.euler*b)*mp.gamma(eta)/(2*h*mp.gamma(h)*mp.gamma(4*h-1))
            return fac*pref*(z*(1-z))**b*mp.fsum(ans)
        return evaluate
    return point
def contour(f,n=20,r='.013',order=7):
    arg=[mp.mpf(r)*mp.expjpi(mp.mpf(2*k)/n)for k in range(n)]
    y=list(map(f,arg))
    return [mp.fsum(v*b**k for b,v in zip(arg,y)).real/n for k in range(order,-1,-1)]
def run():
    mp.dps=38
    data={tuple(a['masks']):a for a in json.load(open(root/'results/v16atlas.json'))}
    seen=set();out=[]
    for c,k,e,N in parents():
        if c in seen or k!=0:continue
        d=data[e]
        if max(map(int,d['hist']))<4 or min(d['lower'])<0:continue
        V=np.array(d['rays']);cones=subdiv(V,factors(e,False))
        L=np.array(d['lower'])[cones];ii=int(np.argmax((L<=0).sum(1)))
        R=list(map(int,cones[ii]));x=[mp.mpf(i+3)/(len(R)+6)for i in range(len(R))]
        g=prepare(d,R,N,mp.mpf('.5'))(x)
        a=contour(g,24,'.013');b=contour(g,32,'.01')
        err=max(abs(i-j)/(1+abs(j))for i,j in zip(a,b))
        print(c,e,R,err,mp.nstr(b,6),flush=True)
        assert err<1e-18
        out.append(dict(color=c,masks=e,indices=R,scaled=float(err),local_b=list(map(str,b))))
        seen.add(c)
        if len(seen)==6:break
    (root/'results/v16local.json').write_text(json.dumps(dict(scope='one point of one subtracted sector per color at z=.5, eps weight 0, NOT integrated',powers=list(range(-7,1)),samples=out),indent=1)+'\n')
if __name__=='__main__':run()
