"""Exact elliptic t integral and geometrically convergent analytic v summation."""
from v8full import read,Full,sample,Q,root,log,R,I,v,t,json,gzip,sys,lcm
from flint import arb,acb,arb_mat,acb_poly,arb_poly,ctx
from math import comb,prod
from v8ell import shape_data
from v8hermite import su3
colors=('FFF','FFA','FAA','FFf','FAf','S')
def terms(A):return [(int(i),int(j),a) for (i,_,j),a in A.terms()]
def encode(A):
    s=lcm(*(int(a.q) for a in A.coeffs()))
    return [str(s),[[i,j,str((a*s).p)] for i,j,a in terms(A)]]
def decode(A):
    s,z=A
    return R.from_dict({(i,0,j):Q(w) for i,j,w in z})/Q(s)
dest=root/'results/v8kernel.json.gz'
def generate():
    data={c:read(c) for c in colors}
    B=I
    for u,b in data.values():B=B*(b/B.gcd(b))
    B=B/B.leading_coefficient()
    M={c:a*(B/b) for c,(a,b) in data.items()}
    print('common',B.degrees(),[a.degrees() for a in M.values()])
    with gzip.open(dest,'wt',compresslevel=5) as f:
        json.dump(dict(B=encode(B),A={c:encode(p) for c,p in M.items()}),f)
def load():
    with gzip.open(dest,'rt') as f:r=json.load(f)
    return decode(r['B']),{c:decode(p) for c,p in r['A'].items()}
def bern(f,l,r,b,c):
    # Bernstein enclosure on a real rectangle, recursively subdivided in t
    a,_,d=map(int,f.degrees())
    p=f.compose(l+v*(r-l),I,b+t*(c-b))
    val=terms(p)
    u=[sum(x*comb(i,m)*comb(j,k)/comb(a,m)/comb(d,k) for m,k,x in val if i>=m and j>=k)
        for i in range(a+1) for j in range(d+1)]
    if min(u)>0 or max(u)<0:return min(map(abs,u))
    assert c-b>Q(1,100000)
    return min(bern(f,l,r,b,(b+c)/2),bern(f,l,r,(b+c)/2,c))
def bounds(B,M):
    # proof by exact divisibility that every v root is real for real physical t
    P=Full(sample())
    full=P.H**10
    for m,p in P.mm.items():
        full*=((p*P.conj(p,1))%P.g)**2
    assert not full%B
    a,b,c,d,*_=shape_data(sample())
    l=Q(-1,20);r=1-l;b0=Q(31269,100000);c0=Q(69828,100000)
    assert b>b0 and c<c0
    scale,facts=B.factor()
    lower=abs(scale)*prod(bern(f,l,r,b0,c0)**j for f,j in facts)
    top=max(sum(abs(a)*r**i*c0**j for i,j,a in terms(p)) for p in M.values())
    return lower,top
def nodes_T(p,w):
    coeff=[arb(0)]*(int(p.degrees()[2])+1)
    for i,k,a in terms(p):coeff[k]+=arb(a)*w**i
    return coeff
def eval_at(nodes,A):
    n,_,m=map(int,A.degrees())
    V=arb_mat([[x**i for i in range(n+1)] for x in nodes])
    M=arb_mat(n+1,m+1)
    for i,k,a in terms(A):M[i,k]=arb(a)
    return (V*M).tolist()
def strip(f,p,j):
    out=[]
    for _ in range(j):
        out.append(f(p))
        f=f.derivative()
    return [a/k for a,k in zip(out,[1,1,2,6,24,120])]
class Ell:
    def __init__(self):
        a,b,c,d,*_=shape_data(sample())
        self.a=a;self.b=b
        n=self.n=(c-b)/(c-a)
        m=self.m=n*(d-a)/(d-b)
        w=self.w=2/((c-a)*(d-b)).sqrt()
        K=self.K=acb(m).elliptic_k().real
        E=acb(m).elliptic_e().real
        P=acb.elliptic_pi(acb(n),acb(m)).real
        P2=P+(n*E+(m-n)*K+(n*n-m)*P)/(2*(m-n)*(n-1))
        self.F=acb_poly.from_roots([a,b,c,d])
        M=[w*K,w*(a*K+(b-a)*P),w*(a*a*K+2*a*(b-a)*P+(b-a)**2*P2)]
        M.append(-sum(i*self.F[i].real*M[i-1] for i in range(1,4))/4)
        self.M=M
    def moments(self,p,k):
        n=self.n*(self.a-p)/(self.b-p)
        r=self.n/n
        out={1:self.w*(r*self.K+(1-r)*acb.elliptic_pi(acb(n),acb(self.m)))/(self.b-p)}
        for j in range(3):out[-j]=sum(comb(j,i)*(-p)**(j-i)*self.M[i] for i in range(j+1))
        f=strip(self.F,p,5)
        for j in range(2,k+1):
            out[j]=sum((i-2*(j-1))*f[i]*out[j-i] for i in range(1,5))/(2*(j-1)*f[0])
        return out
    def value(self,F,e,A,B):
        # At a generic v every t pole is at most quadratic algebraic in v.
        poles=[]
        for f,k in F:
            a=nodes_T(f,e)
            if len(a)==2:poles.append((-acb(a[0])/a[1],k))
            if len(a)==3:
                u=acb(a[1]**2-4*a[0]*a[2]).sqrt()
                for sign in [-1,1]:poles.append(((-a[1]+sign*u)/(2*a[2]),k))
        assert sum(k for _,k in poles)==len(B)-1
        assert all(not p.overlaps(q) for i,(p,_) in enumerate(poles) for q,_ in poles[:i])
        y=acb_poly(B)
        nums=[acb_poly(a) for a in A]
        vals=[sum((p//y)[i]*self.M[i] for i in range(4)) for p in nums]
        for p,k in poles:
            moments=self.moments(p,k)
            jet=strip(y,p,2*k)
            assert all(u.contains(0) for u in jet[:k])
            d=jet[k:]
            for i,N in enumerate(nums):
                c=strip(N,p,k)
                for j in range(k):
                    c[j]=(c[j]-sum(d[h]*c[j-h] for h in range(1,j+1)))/d[0]
                    vals[i]+=c[j]*moments[k-j]
        assert all(u.is_finite() and u.imag.contains(0) for u in vals)
        return [u.real for u in vals]
def evaluate(N=260,prec=768,save=False):
    ctx.prec=prec
    B,M=load();lo,hi=bounds(B,M)
    F=[(f,int(j)) for f,j in B.factor()[1] if f.degrees()[2]]
    math=Ell()
    rho=arb(3)/2
    err=4*math.M[0]*arb(hi/lo)*rho**(1-2*N)/(rho-1)
    log('bound',err.str(8))
    nodes,weights=zip(*(arb.legendre_p_root(N,j,weight=True) for j in range(N)))
    nodes=[(x+1)/2 for x in nodes]
    A=[eval_at(nodes,M[c]) for c in colors]
    D=eval_at(nodes,B)
    results=[arb(0)]*len(colors)
    for j,(e,w) in enumerate(zip(nodes,weights)):
        vals=math.value(F,e,[u[j] for u in A],D[j])
        results=[s+x*w/2 for s,x in zip(results,vals)]
        if j%50==0:log('node',j,min(x.rel_accuracy_bits() for x in vals))
    report=dict(N=N,prec=prec,lower=str(lo),majorant=str(hi),error=err.str(20),values={})
    physical=arb(0)
    for c,s in zip(colors,results):
        z=s+arb(0,err.upper())
        physical+=su3()[c]*z
        log(c,z.str(46),s.rel_accuracy_bits())
        report['values'][c]=z.str(46)
    report['values']['SU3']=physical.str(46)
    log('SU3',physical.str(46))
    if save:
        assert physical.rel_accuracy_bits()>100
        (root/'results/v8period.json').write_text(json.dumps(report,indent=1)+'\n')
    return report
if __name__=='__main__':
    if '--generate' in sys.argv:generate()
    evaluate(save=True)
