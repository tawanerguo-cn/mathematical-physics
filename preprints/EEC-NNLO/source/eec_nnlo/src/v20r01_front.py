"""Integrate the projective outer variables, then Taylor expand at fixed x,y,t.
The two azimuthal variables below are G=zxy and D=y(1-zx)(v-t).
Alpha simplex in variables l,r,M=1-l-r.  For two nodes r=1-l."""
from collections import defaultdict
from math import factorial as fac,comb,prod
import gzip,json,time
from flint import fmpq_mpoly_ctx as Ctx
from v20r01_source import selected,folder,load_source,save_lines,packed
from v20r00_angle import base

S=Ctx.get(tuple('ACDEFijkb'))
C=Ctx.get(tuple('xytrlbGD'))
x,y,t,r,l,b,G,D=C.gens()
m=1-x-y
M=1-l-r
zero=C.constant(0)
one=C.constant(1)
edge={3:G,5:(x-G)*t,6:(y-G)*t+D,9:(x-G)*(1-t),10:(y-G)*(1-t)-D,12:m+G}
def inv(a):return sum((p for k,p in edge.items()if k&a==k),zero)
def rising(p,h):return prod((p+i for i in range(h)),start=one)
def binom(p,h):return (-1)**h*rising(-p,h)/fac(h)
def cuts(E,N,I,n,g,color=None):
    """Return (colour,z power,outer monomial):poly; a common Gamma(-n-E3-b)
    and (xy)^q for each azimuth-independent z order q are split off."""
    A=E.count(3)
    O=[i for i in range(len(N))if i not in I]
    assert len(O)<=2
    U=defaultdict(lambda:zero)
    R0=r if len(I)==3 else 1-l
    boundary=[edge[k].subs({'G':0,'D':0})for k in (5,9,6,10,12)]
    for (c,q,h,p,*uv),F in load_source(g,n):
        if color is not None and c!=color:continue
        # q = S12 - E3 + h, h = sum(out exponents+1)-A_integer.
        # Cancellations before taking derivatives in G,D are essential.
        invariants=boundary if q==n else [edge[k]for k in (5,9,6,10,12)]
        v=S.from_dict(F).compose(*invariants,l,R0,M,b)
        if not v:continue
        if len(O)==2:cross=inv(N[O[0]]^N[O[1]])
        for a in range(n-q+1 if O else 1):
            for j in range(a+1 if len(O)==2 else 1):
                # j factors of the outer-outer quadratic; a-j from H.
                if j and not cross:continue
                w=v*rising(-n-A-b,n+A-h-a)*(l*R0)**a*binom(p-2*b,a-j)
                if j:w*=(-cross)**j/fac(j)
                for k in range(a-j+1 if len(O)==2 else 1):
                    u=tuple(q0+e for q0,e in zip(uv,(a-k,k+j)))
                    factor=comb(a-j,k)*prod(fac(i)for i in u)
                    U[c,q+a,u]+=w*factor
    return {k:v for k,v in U.items()if v}

def unpack(F,N):
    """Keep G^i D^j with 2i+j <= 2N."""
    T=defaultdict(dict)
    for k,v in F.terms():
        if 2*k[-2]+k[-1]<=2*N:T[k[-2:]][k[:-2]+(0,0)]=v
    return {k:C.from_dict(v)for k,v in T.items()}
def inspect(g,n=0):
    for h,i,E,N,I,low in selected():
        if g!=h:continue
        tic=time.perf_counter()
        T=cuts(E,N,I,n,g)
        print('cuts',g,E,N,low,time.perf_counter()-tic,len(T),sum(map(len,T.values())),flush=True)
        Y={k:unpack(F,n-k[1])for k,F in T.items()}
        print('terms',g,time.perf_counter()-tic,[(k,len(v),sum(map(len,v.values())))for k,v in Y.items()],flush=True)

# Denominator signed powers x,y,m,t,1-t,P,1-x,1-y,U,V,W.
def denominators(E,N,I):
    O=[i for i in range(len(N))if i not in I]
    R0=r if len(I)==3 else 1-l
    alphas=[l,M,R0]if len(I)==3 else[l,R0]
    ds=[]
    for k in sorted(set(E)-{3}):
        ds.append((base[k]+(0,)*3,inv(k),E.count(k)))
    f=x if len(I)==2 or (N[I[0]]^N[I[1]])==1 else y
    PU=(x+y)*R0+(f*M if len(I)==3 else 0)
    PV=x+y-PU
    for a in O:
        q=sum(alphas[i]*inv(N[a]^N[j])for i,j in enumerate(I))
        q0=q.subs({'G':0,'D':0})
        ind=[0]*11
        if q0==1-PU:ind[10]=1
        else:
            ind[5]=1
            V=PU if a<I[0]else PV
            ind[8 if a<I[0]else 9]=1
            if q0==t*V:ind[3]=1
            else:assert q0==(1-t)*V;ind[4]=1
        ds.append((tuple(ind),q,1))
    out=[]
    for key,q,h in ds:
        w=q.derivative('G');u=q.derivative('D')
        assert not (w.derivative('G') or u.derivative('D') or w.derivative('D'))
        out.append((key,w,u,h))
    return out,len(O),int(f==y)

def den_series(E,N,I,g,n,color=None,split=unpack):
    ds,no,swap=denominators(E,N,I)
    # a coefficient list in the variables G=zxy,D. Multiply by 1/(1+Delta)^h
    # using the homogeneous recurrence binom(-h,i).
    T=defaultdict(lambda:zero)
    for (col,q,U),F in cuts(E,N,I,n,g,color).items():
        tmp=split(F,n-q)
        if not tmp:continue
        h=tuple(d[-1]+(U[k-len(ds)+no] if k>=len(ds)-no else 0)for k,d in enumerate(ds))
        for (a,j),v in tmp.items():
            T[col,q+a,j,h]+=v
    # h already includes the remaining outer powers.
    for z0,(key,w,u,h0)in enumerate(ds):
        if not w and not u:continue
        V=defaultdict(lambda:zero)
        for (c,q,j,H),F in T.items():
            if not F:continue
            Z={(q,j):F}
            for k in range(1+2*(n-q)-j):
                p=H[:z0]+(H[z0]+k,)+H[z0+1:]
                W=defaultdict(lambda:zero)
                for (s,i),v in Z.items():
                    V[c,s,i,p]+=v*((-1)**k*comb(H[z0]+k-1,k))
                    if u and 2*s+i+1<=2*n:W[s,i+1]+=v*u
                    if w and 2*s+i+2<=2*n:W[s+1,i]+=v*w
                Z=W
                if not Z:break
        T=V
    return ds,swap,T

def pwden(E,N,I,g,n):
    ds,swap,T=den_series(E,N,I,g,n)
    A=E.count(3)
    T2=defaultdict(lambda:zero)
    for (c,q,j,H),F in T.items():
        if not F:continue
        d=tuple(sum(a*e[0][k]for a,e in zip(H,ds))for k in range(11))
        # Complete the average. y^j(1-zx)^j Z^(j-i) (1-Z)^i.
        for i in range(j//2+1):
            for a in range(n-q-j+i+1):
                for h in range(n-q-j+i-a+1):
                    if h and not j:continue
                    for v in range(n-q-j+i-a-h+1):
                        k=q+j-i+a+h+v
                        L=(d[0]-q-a,d[1]-q-a-j-h,d[2]-j+i+a,d[3]-i,d[4]-i,*d[5:])
                        U0=(1-2*t)**(j-2*i)*binom(b+j-i,a)*binom(b+i,v)*(-1)**v
                        val=fac(j)//fac(j-2*i)//fac(i)*(comb(j+h-1,h)if h else 1)
                        # Strip (b+1)_i using a common denominator (b+1)_icap.
                        icap=n+A+1
                        assert icap>=i
                        weight=val*rising(b+1+i,icap-i)*U0
                        T2[c,k,L]+=F*weight
    return swap,{k:v for k,v in T2.items()if v}


def simplify(sw,T,N,I):
    groups=defaultdict(list)
    for (c,k,d),F in T.items():groups[c,k,d[6:]].append((d[:6],F))
    out={}
    for (c,k,d),L in groups.items():
        a=tuple(map(max,zip(*(v[0]for v in L))))
        Z=sum((F*prod(e**(p-q)for p,q,e in zip(a,d0,(x,y,m,t,1-t,x+y))if p!=q)for d0,F in L),zero)
        if not Z:continue
        if sw: Z=Z.compose(y,x,t,r,l,b,G,D)
        U,V=(a[1],a[0])if sw else a[:2]
        X,Y=(d[1],d[0])if sw else d[:2]
        key=c,k,U,V,a[2],a[5],X,Y,*d[2:]
        h,W=polar(Z,a)
        if W:out[key]=(a[3],a[4],h,W)
    return out
def polar(Z,a):
    # Integrate t after putting its powers over a common denominator.
    h=max(int(Z.degrees()[2]),0)
    tab=defaultdict(dict)
    for p,v in Z.terms():tab[p[2]][p[:2]+(0,)+p[3:]]=v
    A=1-a[3]+b;B0=1-a[4]+b
    W=sum((C.from_dict(F)*rising(A,i)*rising(A+B0+i,h-i)for i,F in tab.items()),zero)
    return h,W
def front(g,n=0,log=False):
    for h,i,E,N,I,low in selected():
        if g!=h:continue
        tic=time.perf_counter()
        sw,T=pwden(E,N,I,g,n)
        V=simplify(sw,T,N,I)
        if log:print(g,len(T),sum(map(len,T.values())),len(V),sum(len(w[-1])for w in V.values()),round(time.perf_counter()-tic,2),flush=True)
        return V
def save(g,n=0):
    path=folder(n)/f'f{g}.gz'
    if path.is_file():return
    tmp=path.with_suffix('.part')
    V=front(g,n,True)
    def pack():
        yield [g,n]
        for k,(a,d,h,F)in sorted(V.items()):
            yield [list(map(int,k)),int(a),int(d),int(h),[(packed(p[:2]+p[3:6]),str(v))for p,v in F.terms()]]
    save_lines(tmp,pack())
    tmp.replace(path)
def read(g,n,path=None):
    with gzip.open((folder(n) if path is None else path)/f'f{g}.gz','rt',encoding='utf8')as fp:
        assert json.loads(next(fp))==[g,n]
        for line in fp:
            k,a,d,h,F=json.loads(line)
            yield k,a,d,h,F
if __name__=='__main__':
    import sys
    n=int(sys.argv[1])if len(sys.argv)>1 else 0
    for g,*_ in selected():save(g,n)

