"""Unordered simplex subtractions in triple collinear. b=h-1=-epsilon."""
from v9tc import R,np,mp,json,root,roots_legendre,log
from v9factor import read
from v9dipole import angular,cdr
from scipy.special import spence
# split, 2 Casimir, Casimir change, independent/gg/fermion double soft
cfg={'FFF_Q':('q',2,0,1,0,0),'FFA_Q':('q',0,1,0,1,0),
     'FAA_G':('g',2,1,1,1,0),'FFf_Q':('0',0,0,0,0,1),
     'FFf_G':('f',0,2,0,0,0),'FAf_G':('f',2,-1,0,0,1)}
def overlaps(key,b):
    typ,C,D,i,g,f=cfg[key]
    h=1+b;B=mp.beta(h,h)
    P=(1+2*b)/b
    L,K,_=angular(b,True)
    # b^4 times the two integrated projections. All three energy orderings included.
    ds=cdr(-b)**2*b**2/4*(i*8*P*P+g*L+2*f*K)
    X=mp.beta(1+h,1+h)
    G=mp.gamma(1+b)*mp.gamma(1-b)
    Y=mp.beta(b,b)
    d,e={'q':(2*Y+(-3+b)*B-4/b,-3+b),
         'g':(2*Y-4*B+2*X-4/b,-mp.mpf(11)/3),
         'f':(2*B-4*X/h,2-2/(3*h)),'0':(0,0)}[typ]
    single=cdr(-b)**2/B*(1+2*b)*b/2*(C*d+D*G*e/2)
    return ds,single
def coefficients(fn,n=28):
    r=mp.mpf('.019')
    rows=[(w,fn(-w*r)) for w in [mp.expjpi(2*mp.mpf(j)/n) for j in range(n)]]
    return [[float(mp.re(mp.fsum(w**(-k)*v[l] for w,v in rows))/(n*r**k)) for k in range(5)] for l in range(len(rows[0][1]))]
def prod(a,b):
    return np.array([a[0]*b[0],a[0]*b[1]+a[1]*b[0],a[0]*b[2]+a[1]*b[1]+a[2]*b[0]])
def E(x):
    return np.array([x*0+1,x,x*x/2])
def poly(v,t,u):
    q=read(v)
    if not q:return np.zeros((3,*t.shape),dtype=R)
    d=q.degrees()
    a=np.zeros((3,d[5]+1,d[6]+1),dtype=R)
    for k,c in q.terms():
        if k[10]<3:a[k[10],k[5],k[6]]=R(int(c.p))/int(c.q)
    return np.array([np.polynomial.polynomial.polyval2d(t,u,z) for z in a])
def rat(pair,t,u):
    a,d=[poly(v,t,u) for v in pair]
    for i in range(3):
        for j in range(i):a[i]-=a[j]*d[i-j]
        a[i]/=d[0]
    return a
def G(v):
    # v=1-R. Euler transformed 2F1
    r=E(np.log(v))
    r[2]+=spence(v.astype(float))
    return r
def full(q,t,u):
    D=1+t+t*u
    V=[u*D/((1+u)*(1+t*u)),D/((1+t)*(1+u)),D/((1+t)*(1+t*u)),1+0*D]
    return sum(prod(rat(pair,t,u),G(v)) for pair,v in zip(q,V))
def point(key,q,t,u):
    typ,C,D,*_=cfg[key]
    M=1+t+t*u
    xs=[1/M,t/M,t*u/M]
    F=full(q,t,u)
    for j,r in enumerate(xs):
        y,z=[w for i,w in enumerate(xs) if i!=j]
        a=y+z
        # exact homogeneous double soft, with unit upper bound on the sum
        F-=r*prod(E(-np.log(r)),full(q,t*0,z/y))
        # single after subtraction. u is not the soft fraction here.
        p=y/a;l=z/a;X=p*l
        if typ=='0':continue
        if typ=='g':W=E(0*t)*2*(1-X)**2
        if typ=='q':W=np.array([2-3*X,X,X*0])
        if typ=='f':W=np.array([2*X-4*X**2,4*X**2,-4*X**2])
        sig=2 if typ in ('q','g') else 0
        A=C*(W-sig*(p*E(-np.log(p))+l*E(-np.log(l))))
        B=D*prod(E(np.log(r/X)),W-sig*E(0*t))
        B[2]+=R(str(mp.zeta(2)))*B[0]
        F-=a/3*prod([1,2,0],prod(E(-2*np.log(a)),A+B))
    return prod(E(np.log(t*t*u/M**3)),F)
def integral(n):
    p,w=roots_legendre(n);p=(p.astype(R)+1)/2
    w=w.astype(R)*R('1.5')/p
    t,u=np.meshgrid(p**3,p**3,indexing='ij')
    raw=json.loads((root/'results/v9ordered.json').read_text())
    co=[3,-6,12-6*R(str(mp.zeta(2)))]
    return {k:prod(co,(point(k,q,t,u)@w)@w)*[1,-1,1] for k,q in raw.items()}
def run():
    mp.dps=44
    values=json.loads((root/'results/v9tc.json').read_text())
    out={}
    low=integral(30);high=integral(62)
    for k,w in values.items():
        ds,sh=coefficients(lambda b:overlaps(k,b))
        rem=np.array(w['high'])-ds-sh
        diff=max(abs(rem[2:]-high[k])/(1+abs(high[k])))
        log(k,rem,high[k],diff)
        out[k]=dict(ds=ds,single=sh,remainder=rem.tolist(),direct=high[k].astype(float).tolist(),
                    scaled=float(diff),direct_low=low[k].astype(float).tolist())
    assert max(q['scaled'] for q in out.values())<1e-5
    assert max(abs(x) for q in out.values() for x in q['remainder'][:2])<1e-12
    return out
if __name__=='__main__':
    (root/'results/v10forest.json').write_text(json.dumps(run(),indent=1)+'\n')
