"""The dual central triangles 9 and 10.  The compensating boundary is at t~z->0."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_Cedge import *
import v20backr3_eval as ev

@cache
def dual(k,mu):
    A,T4,T8,v=mu[:4]
    o=v+1
    g=k-o-(mu[4]+1 if len(mu)>4 else 0)
    h=T8-g
    w=R(prod(fac(a) for a in mu[3:]))*beta(T4+1-g,A+h+2-o)
    return g,h,-A-h-2+o,o,w

@lru_cache(30000)
def pref0(k,mu,G,d,e,p):
    g,c,j,o,w=dual(k,mu)
    r=w*ev.pre(g,G,d,e,0,p)
    assert r.val()>=-3
    return series(r).right_shift(5)

def rows0(ix):
    for (c,n,k,z,d,e,f,p,s,mu),v in expanded(ix):
        g,h,j,o,w=dual(k,mu)
        yield (c,n,-z,d+z,e-z+p-s-o,f-g,s,p,h,j,o,k,mu),v

def scalarx(ix):
    B=defaultdict(P)
    for (c,n,z,d,e,f,p,s,h,j,o,k,mu),v in rows0(ix):
        for D,E,F,J,Y,t in ev.angular(d,e,f,p,False):
            if D>=0 and E>=0 and not J:continue
            key=c,n,z+d,s+Y-D-E-J-1,(h,j,-o),-F-D-E-J,D,E,0,J
            y=pref0(k,mu,-F,D,E,J)
            B[key]+=(v*y*t).truncate(10)
    H=defaultdict(list)
    for k,v in B.items():
        if v:H[tuple(i for i,t in enumerate(k[-4:])if t<0)].append((k,v))
    return H

@cache
def bi(a,d,j):
    return prod((P([a-k,d])for k in range(j)),start=P([1]))/Q(fac(j))
@cache
def fsmall(f,p,s,K):
    T=defaultdict(P)
    for i in range(K+1):
        for j in range((K-i)//2+1):
            v=bi(f,1,i+j)*comb(i+j,i)
            for h in range(K-i-2*j+1):
                q=v*C(p,h)*C(s,K-i-2*j-h)
                if not q:continue
                for r in range(i+1):
                    for t in range(i-r+1):
                        D=f+p-i-j-h+r;E=j+h+t
                        T[D,E]+=q*(comb(i,r)*comb(i-r,t)*(-1)**(i-r-t))
    return [(*k,v)for k,v in T.items()if v]

@cache
def beta0(h,j,o,l):
    v=R()
    for m in range(l+1):
        n=l-m
        u=poch(h+1+l,1)*poch(o-1-h-m,-1)/fac(o+n-1)
        v+=u*bi(j,-1,m)*C(-o,n)
    return series(v)if v else P()
@cache
def base0(k,mu):
    g,h,j,o,w=dual(k,mu)
    return series(w*poch(g,-1)/(2*(1+b)))

def edge(ix):
    D=defaultdict(P)
    for (c,n,z,d,e,f,p,s,h,j,o,k,mu),v in rows0(ix):
        K=f+p-z-h-1+o
        if K<0:continue
        w=v*base0(k,mu)
        for l in range(K+1):
            t=w*beta0(h,j,o,l)
            for g,r,q in fsmall(f,p,s,K-l):
                D[c,n,d+g,e+r]-=t*q
    return finish(D)

def file(ix,stop):return results/'v20backm2_dp'/f'cx_{ix}_{-stop}.json'
def calc(ix,stop,show):
    start=time.monotonic()
    T=defaultdict(int)
    for neg,terms in sorted(scalarx(ix).items()):
        g=ev.Plan(7,neg)
        t=g.table(terms)
        print(ix,neg,len(terms),ev.search(g.polys),round(usage()[1]),round(time.monotonic()-start,2),flush=True)
        for key,v in ev.solve(g,t,stop,show=show).items():T[key]+=v
    A=ev.norm(False)
    U=defaultdict(int)
    for (c,n,j),v in T.items():
        if not v:continue
        for i in range(stop-j+1):U[c,n,j+i]+=v*A[i]
    adj=edge(ix)
    for c,n,j,x in adj:
        if j<=stop:U[c,n,j]+=sp.sympify(x)
    rows=[[*k,str(sp.expand(x))]for k,x in sorted(U.items())if sp.expand(x)]
    write(file(ix,stop),dict(index=ix,stop=stop,terms=rows,edge=adj))
    print(ix,'terms',len(rows),'edge',len(adj),'time',round(time.monotonic()-start,2),flush=True)

def merge(stop):
    T=defaultdict(int)
    for ix in (9,10):
        for c,n,j,x in read(file(ix,stop))['terms']:T[c,n,j]+=sp.sympify(x)
    out=[[*k,str(sp.expand(v))]for k,v in sorted(T.items())if sp.expand(v)]
    write(results/('v20backm2_Cx.json'if not stop else f'v20backm2_Cx{-stop}.json'),dict(indices=[9,10],stop=stop,terms=out))
    print(out,flush=True)
if __name__=='__main__':
    stop=int(sys.argv[1])
    for ix in (9,10):
        if not file(ix,stop).exists():calc(ix,stop,'show'in sys.argv)
    merge(stop)
