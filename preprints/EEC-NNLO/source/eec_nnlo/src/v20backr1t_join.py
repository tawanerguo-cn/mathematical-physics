"""One-variable Gauss integral and both orders of overlap subtraction."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backr1t_triangle import *
dg=tuple((-1)**n+2**n-1 for n in range(2,7))
@cache
def fac(i,A,m):
    return prod((-(i-k+A*b)/(k+1)for k in range(m)),start=R(1))
@cache
def K0(n):
    if n==0:return R(0)
    return b*poch(n,1)/poch(n+1,2)
@cache
def K1(n):
    if n==0:return R(1)
    return 2*b*sum((K1(j)for j in range(n)),R(0))/(n-b)
@lru_cache(40000)
def bridge(i,j,A,B):
    # Coefficients of the regular gamma factor G(A,B) and the finite master K[-1,0].
    m=R(0);n=R(0)
    def inc(a,d,t=1):
        nonlocal m,n
        u,v=bridge(a,d,A,B)
        m+=u*t;n+=v*t
    if i<0 and j<0:
        inc(i+1,j);inc(i,j+1)
    elif j>0:
        inc(i,j-1);inc(i+1,j-1,-1)
    elif i>0 and j<0:
        inc(i-1,j);inc(i-1,j+1,-1)
    elif j<0:
        h=b/(j+1+(B+1)*b)
        inc(-1,j+1,h*(A-2));m+=h*betaR(0,j,A,B)
    elif i<-1:
        h=b/(i+1+(A-2)*b)
        inc(i+1,-1,h*(B+1));m-=h*betaR(i+1,-1,A,B)
    elif i==-1:n=R(1)
    else:
        h=1/(i+1+(A+B-1)*b)
        inc(i-1,0,h*(i+(A-2)*b));m+=h*b*betaR(i,0,A,B)
    return m,n
@lru_cache(40000)
def corner(i,j,A,B,k):
    v=R(0);w=R(0)
    if i<0:
        if not k:v+=fac(j,B,-1-i)/(A*b)
        else:v+=sum((K0(r)*fac(j,B,-1-i-r)for r in range(1,-i)),R(0))/(A*b)
    if j<0:
        if not k:v+=fac(i,A,-1-j)/(B*b)
        else:
            v+=sum((K1(r)*fac(i,A,-1-j-r)for r in range(-j)),R(0))/(B*b)
            w-=fac(i,A-2,-1-j)/((B+1)*b)
    return v,w
def tri_value(data,h,reverse=False):
    nodes,uv=data
    T={(c,-1):q for c,q in uv.items()}
    D={}
    for key,p,rows in nodes:
        c,xi,yi,soft,idx,sy,sd,pair,q=key
        X=(1+(xi>=2))*h
        A=(1+(yi>=2))*h+sy;B=(2-(yi>=2))*h+sd
        outside=norm()[0]*fac(pair,3*h-X,q)/(X+soft)
        for (unused,v),P0 in rows.items():
            assert unused==0
            i=p[1]+v;j=p[3]
            # Temporarily count the 1/b from the x endpoint by a shift in LO.
            if idx:m,n=bridge(i,j,A,B)
            else:m,n=betaR(i,j,A,B),R(0)
            if m:addto(D,(c,combine(common,betaG(A,B)),0),P0*poly(m*outside,-1,5))
            if n:
                assert n.val()>=0
                addto(D,(c,(A,B),1),P0*poly(n*outside,0,5))
            if xi%2==int(reverse):
                u,w=corner(i,j,A,B,idx)
                if u:addto(D,(c,common,0),-P0*poly(u*outside,-1,5))
                if w:addto(D,(c,combine(common,dg),0),-P0*poly(w*outside,-1,5))
    for (c,G,m),W in D.items():
        if not m:record(T,c,W,LO-2,G)
        else:
            A,B=G
            for j,q in enumerate(W.coeffs()):
                if not q:continue
                r=j+LO-1
                assert r>=-3
                v=sp.Rational(int(q.p),int(q.q))
                if r+1<=-1:addto(T,(c,r+1),v*sp.zeta(2))
                if r+2<=-1:addto(T,(c,r+2),-v*(3+A+2*B)*sp.zeta(3))
    return simplify(T)
def runtriangle():
    data=tridata();T={};t0=time.monotonic()
    print('nodes',len(data[0]),data[1],flush=True)
    for h in range(2,12):
        T[h]=tri_value(data,h)
        U=tri_value(data,h,True)
        assert T[h]==U,(h,simplify({k:T[h].get(k,0)-U.get(k,0)for k in set(T[h])|set(U)}))
        print(h,round(time.monotonic()-t0,3),usage(),flush=True)
    writeout(T,'triangle_eval')
    return T
def finalize():
    T=readout('triangle_eval');U=readout('beta_eval')
    assert set(T)==set(U)
    both={h:simplify({k:T[h].get(k,0)+U[h].get(k,0)for k in set(T[h])|set(U[h])})for h in T}
    R0=rational_samples(both)
    payload=dict(terms=pack(R0),b_bounds=[-5,-2],chi_bounds=[-3,-1],
        definition='[s_t^-1] H(chi,b,s_t)/(chi*b), both t=0 and t=1, before subtraction of X,Y overlaps',
        samples=sorted(T),colors=list(colors),counts=json.loads((results/'v20backr1t_count.json').read_text(encoding='utf8')))
    (results/'v20backr1t.json').write_text(json.dumps(payload,indent=1),encoding='utf8')
    print(payload['terms'],flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:runtriangle()
    finalize()
