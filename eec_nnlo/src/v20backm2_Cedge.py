"""Endpoint transport when the rapidity coordinate changes to D/(E*z)."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backm2_Cpush import *

@cache
def C(n,k):return prod(n-i for i in range(k))//fac(k)
@cache
def ext(f,p,s,k,far):
    """z^k at zero, or z^-k at infinity, after removing leading powers."""
    out=Counter()
    for i in range(k+1):
        for j in range((k-i)//2+1):
            u=C(f,i+j)*comb(i+j,i)
            if not u:continue
            for h in range(k-i-2*j+1):
                v=u*C(p,h)*C(s,k-i-2*j-h)
                if not v:continue
                for r in range(i+1):
                    for t in range(i-r+1):
                        D=j+h+r;E=f+p-i-j-h+t
                        out[(D,E)if far else(E,D)]+=v*comb(i,r)*comb(i-r,t)*(-1)**(i-r-t)
    return tuple((*k,w)for k,w in out.items()if w)

@cache
def scale(x,y,r,l):
    if r is None:return P([int(not l)]).left_shift(8)
    v=prod((P([r-j,1])for j in range(l)),start=P([1]))/fac(l)
    return v*series(beta(1+x+r-l,y+1))

@cache
def psi(n,s):
    v=R()
    if n>0:
        for j in range(1,n):v+=1/(j+b*s)
    else:
        for j in range(n,1):v-=1/(j+b*s)
    return v
@cache
def pref(d,e):
    if e>=0:
        v=poch(d+1,2)*poch(e+1,1)*poch(-1-d-e,-2)*((-1)**e*fac(e))
        v/=poch(-d,-1)*poch(2+d+e,3)
        return series(v),P()
    g=bubble(d,-e)
    h=psi(1+d,2)-psi(1+e,1)+psi(-d,-1)-psi(-e,0)
    return (series(g*h)if h else P()),series(g)

def transport(ix):
    assert ix in (4,13)
    H=scalar(ix);out=defaultdict(P)
    for (c,n,z,j,d,e,f,p,s,x,y,r),w in H.items():
        for far in (0,1):
            if not far and j:continue
            k=z+f+s+(r or 0)if far else f+p-z
            if k<0:continue
            assert j==-int(r is not None)
            for l in range(1 if r is None else k+1):
                v=w*scale(x,y,r,l)
                for D,E,u in ext(f,p,s,k-l,far):
                    out[c,n,d+D,e+E]+=v*(u if far else -u)
    return finish(out)

def finish(out):
    T=defaultdict(P);U=defaultdict(P)
    for (c,n,d,e),v in out.items():
        if not v:continue
        a,h=pref(d,e)
        T[c,n]+=v*a;U[c,n]+=v*h
    Z=common(False,True)
    V=reg(tuple(sum(t**j for t in (1,1,1))-sum(t**j for t in (1,2))for j in range(2,7)))
    extra=[0]+[(-1)**(j+1)*sp.zeta(j+1)*(2**j-1+(-1)**j)for j in range(1,7)]
    Y=defaultdict(int)
    for c,n in set(T)|set(U):
        for j in range(-6,1):
            q=sp.Rational(str(T[c,n][24+j]))
            q+=sum(v*sp.Rational(str(U[c,n][24+j-i]))for i,v in enumerate(extra))
            for k in range(-j+1):
                Y[c,n,j+k]+=q*sum(Z[r]*V[k-r]for r in range(k+1))
    return [[*k,str(sp.expand(v))]for k,v in sorted(Y.items())if sp.expand(v)]
def edgefile(ix):return results/'v20backm2_dp'/f'edge_{ix}.json'
def compute():
    for ix in (4,13):
        w=transport(ix)
        write(edgefile(ix),dict(index=ix,terms=w))
        print(ix,len(w),w[:2])

def collect9():
    D=defaultdict(int)
    for i in IDS:
        rows=read(dest(i,0))['terms']
        assert rows==read(dest(i,0,True))['terms'],i
        assert [r for r in rows if r[2]<=-2]==read(dest(i,-2))['terms']
        if i in (4,13):rows=rows+read(edgefile(i))['terms']
        for c,n,j,v in rows:D[c,n,j]+=sp.sympify(v)
    out=[[*k,str(sp.expand(v))]for k,v in sorted(D.items())if sp.expand(v)]
    write(results/'v20backm2_C.json',dict(indices=IDS,stop=0,terms=out))
    print(len(out),[r for r in out if r[2]<=-3])
if __name__=='__main__':
    if 'sum'not in sys.argv:compute()
    collect9()
