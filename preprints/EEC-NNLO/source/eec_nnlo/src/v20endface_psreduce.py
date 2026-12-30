"""Iterated logarithmic reduction of the primary mixed detector integrals."""
from v20endface_psbuild import *
import time
from flint import fmpq_poly as Poly
cap=8
ctx.cap=max(ctx.cap,cap)
def blank():return S([],prec=cap)
one=S([1],prec=cap)
eps=S([0,1],prec=cap)
def poly(v):
    vals=[Q(0)]*cap
    for i,c in v.items():
        assert i>=-1
        if i+1<cap:vals[i+1]=Q(str(c))
    return S(vals,prec=cap)
def compact(tab):return {k:v for k,v in tab.items()if v.coeffs()}

@lru_cache(None)
def forms(level,args):
    src=(energy if level==1 else response)(*args)
    d=defaultdict(dict)
    for (l,i,j,a),v in src.items():d[i,j,a][l]=v
    return {k:poly(v) for k,v in d.items()}

@lru_cache(None)
def shape(g,l,f):
    # ordinary positive powers of L_other^l Lcross^f.
    p=(1,0,0,1,-1,0,0) if g else (-1,2,0,1,1,0,0)
    return [(j+k,add(add(mul(j,p),mul(k,(0,1,0,1,0,0,0))),mul(-l-f,unit(5,7))),
             (-1)**k*comb(l,j)*comb(f,k)) for j in range(l+1) for k in range(f+1)]

def precompute(g):
    tab=defaultdict(blank)
    for k,a,ix,iy,mon,l,f,lam,tag,val in projected(g):
        # The k=0 term is the residue in a d^(eta*epsilon) regularization.
        # Its 1/Gamma(k) contributes the corresponding eta*epsilon.
        p=poly(ratio(scalar(tag)))
        t=ratio(val)
        assert min(t)>=0
        w=S([Q(str(t.get(j,0)))for j in range(cap)],prec=cap)
        if not k:w*=eps
        for (i,j,u),h in forms(0,iy).items():
            q=add(mon,mul(lam-j,factor(g)))
            hh=h*p*w
            for t,z,v in shape(g,l,f):
                c,m=norm(add(q,z))
                key=(ix,not k,a,u,m+(t,lam-i-j,i))
                tab[key]+=hh*(c*v)
    return compact(tab)

def lift_at_one(g,row,z,derivative=False):
    # d/dj of j^H F*Y or F*Y itself, evaluated at j=1.
    a=Q(1);u=(0,)*7
    for i,n in enumerate(z):
        c,p=diff(g,0,i,3)
        a*=Q(-c)**n
        u=add(u,mul(n,p))
    if not derivative:
        yield 6+row,u,eps*a
        return
    yield 6+row,u,(1-eps)*eps*a
    for i,(n,M) in enumerate(zip(z,systems(g)[0])):
        # M[0] = -I is already included in H.
        c,p=diff(g,0,i,3)
        t=add(u,mul(-1,p))
        if n:yield 6+row,t,eps*(a*(-c)*n)
        if i:
            for j in range(2):
                if M[row,j]:yield 6+j,t,eps*eps*(a*(-c)*int(M[row,j]))

def reduce_once(g,level,data):
    sys=systems(g)[level]
    d=sys[0].rows
    if level==2:
        # First derivative in a temporary d^(eta*epsilon) regulator.
        # d=0 has a semisimple zero mode. It also isolates the k=0
        # rows where the overall radial Gamma function vanishes.
        sys=[p.row_join(s.eye(d) if i==0 else s.zeros(d)).col_join(s.zeros(d).row_join(p))
             for i,p in enumerate(sys)]
        d*=2
    m=(7,3,0)[level]
    M=[Mat([[int(v)for v in row]for row in u.tolist()])for u in sys]
    @lru_cache(None)
    def operators(i,n):
        W=M[i] if n<0 else sum(M,Mat(d,d))
        out=defaultdict(list)
        for j,T in enumerate(M):
            if i==j:continue
            L=T*Q(-1,n+1)
            V=[L]
            for _ in range(cap-2):
                L=(W*L)*Q(-1,n+1)
                V.append(L)
            for r in range(d):
                for c in range(d):
                    p=[w[r,c] for w in V]
                    if any(p):out[r].append((j,c,S([0]+p,prec=cap)))
        if level==0:
            # Upper endpoint is nonsingular and must be retained explicitly.
            z,h=diff(g,0,i,3)
            L=Mat([[int(a==b) for a in range(d)] for b in range(d)])*Q((-z)**((n+1)%2),n+1)
            V=[L]
            for _ in range(cap-2):
                L=(W*L)*Q(-1,n+1)
                V.append(L)
            for r in range(d):
                for c in range(d):
                    p=[w[r,c] for w in V]
                    if any(p):out[r].append((-1,c,S([0]+p,prec=cap)))
        return out
    @lru_cache(None)
    def rec(i,n,k):
        if n==-1:return {(i*d+k,(0,)*m):one}
        ans=defaultdict(blank)
        for j,y,q in operators(i,n)[k]:
            if j<0:
                z,p=diff(g,level,i,3)
                ans[3*d+y,mul(n+1,p)]+=q
                continue
            P=[0]*len(M);P[i]=n+1;P[j]=-1
            for (l,r,h),w in decomp(g,level,tuple(P)).items():
                if (l,r)==(i,n):
                    assert n>=0 and w==1 and not any(h)
                    continue
                for (c,t),v in rec(l,r,y).items():ans[c,add(t,h)]+=q*w*v
        return compact(ans)
    D=defaultdict(blank)
    out=defaultdict(blank)
    for (key,row,K),v in data.items():
        if level==0:
            ix,res,a=key
            key=(ix,res)
            if a>=0:
                assert a<=1
                for y,z,h in lift_at_one(g,row,K[m:],a==1):out[key,y,add(K[:m],z)]+=v*h
                continue
            assert a==-1
            K=add(K,(0,)*m+(-1,0,0))
        for (i,p,z),w in decomp(g,level,K[m:]).items():D[key,row,i,p,add(K[:m],z)]+=w*v
    for (key,row,i,p,H0),v in D.items():
        if v.coeffs():
            for (y,z),w in rec(i,p,row).items():out[key,y,add(H0,z)]+=w*v
    return compact(out)

def reduction(g):
    start=time.time()
    d=precompute(g)
    d={((ix,s0,a),i,m):v for (ix,s0,a,i,m),v in d.items()}
    print('chart',g,len(d),'raw',time.time()-start,flush=True)
    for l in range(3):
        if l==2:
            z=defaultdict(blank)
            for ((ix,q),j,m),v in d.items():
                for (a,b,i),r in forms(1,ix).items():
                    z[q,2*j+i,add(m,(b,a,0))]+=v*r*(-1)**abs(a)
            d=compact(z)
        d=reduce_once(g,l,d)
        print('stage',l,len(d),'lowest',min(i for f in d.values() for i,v in enumerate(f.coeffs()) if v),
              time.time()-start,flush=True)
    return [[g,s0,j,[str(u) for u in v.coeffs()]]for (s0,j,m),v in sorted(d.items())]

if __name__=='__main__':
    out=[]
    for g in [False,True]:
        out+=reduction(g)
        (ROOT/'results/v20endface_psreduce.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf-8')
