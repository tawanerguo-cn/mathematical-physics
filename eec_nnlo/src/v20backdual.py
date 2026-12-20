"""Orders b^-4 through b^0 for all n<=3 two-gap (12) families, eta FP first."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backdual_period import *
from hashlib import sha256
L=s.log(2);Z=s.zeta(3);D2=s.pi**2/6
BASIS=(1,D2,Z,D2**2,L,L**2,L**3,D2*L,L**4,D2*L**2,Z*L,s.polylog(4,s.Rational(1,2)))
FILE=results/'v20backdual.json'
def direct(h,a,c):
    tag,f,H,u,v,d=h
    assert tag=='A3_A5'and (f,u,v)==(0,0,1)
    g=smooth(((-2,0,1),(1,a,1),(1,c,1),(1,-a-c,1),(3,0,-1),
              (0,c,1),(0,a,1),(0,a+c,-1)))
    out=defaultdict(Q)
    for (col,i,j,l),p in d.items():
        assert (i,j,l)==(0,0,1)
        for k,q in enumerate(p.coeffs()):
            for n,(t,r)in enumerate(g[:5-k]):
                out[col,k+n,max(0,n-1)]+=q*Q(-a-c,2*a*c)*(r-(a+c)*t)
    return {key:v for key,v in out.items()if v}
def one(h,a,c,verbose=False):
    tag=h[0]
    if tag=='A3_A5':return direct(h,a,c)
    x,g=build(h,a,c)
    M=Kernel(tag,a,c)
    try:z=M.integrate(x,verbose)
    finally:M.clear()
    K=M.periods(g)
    out=defaultdict(Q)
    for (i,col),p in z.items():
        for n,r in enumerate(p.coeffs()[:5]):
            if not r:continue
            for l,w in enumerate(K[:5-n]):
                for j in range(12):
                    if w[i,j]:out[col,n+l,j]+=r*w[i,j]
    return {k:q for k,q in out.items()if q}
def evaluate(h,verbose=False):
    out=defaultdict(Q)
    for a,c in PAIRS:
        for key,q in one(h,a,c,verbose).items():out[key]+=q/6
    return {k:q for k,q in out.items()if q}
def formula(t):
    return {str(c):[str(s.expand(sum(s.Rational(int(v.p),int(v.q))*BASIS[j]for (i,k,j),v in t.items()
                                      if i==c and k==n and v)))for n in range(5)]for c in range(len(colors))}
def run():
    st=time.monotonic()
    data=dict(scope='RR internal gaps 12, n=2,3. dlog variables. Average of FP_eta raw radial families. No external factors.',
        colors=colors,orders=[-4,-3,-2,-1,0],totals={},families={},sources={})
    for k in (3,2):
        f=results/f'v20backgap12_pre_{k}.gz'
        data['sources'][f.name]=sha256(f.read_bytes()).hexdigest()
        y=defaultdict(Q)
        data['families'][str(k)]=raw={}
        for h in tab(k):
            t=evaluate(h)
            raw[h[0]]=formula(t)
            for j,q in t.items():y[j]+=q
            print(k,h[0],len(t),raw[h[0]]['0'][:4],round(time.monotonic()-st,2),usage(),flush=True)
        data['totals'][str(k)]=formula(y)
        print(k,'total',data['totals'][str(k)],flush=True)
    FILE.write_text(json.dumps(data,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    return data
if __name__=='__main__':run()
