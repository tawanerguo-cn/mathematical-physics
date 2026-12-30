"""Three ordered gaps in RV. Leading and first subleading Laurent terms."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rvfree import *
from v20backrad_ib import polyXY
import gzip
Z3=(0,0,0)
def pp():return P([])
@lru_cache(25000)
def binparts(u,m,k,sb,rem):
    lead,raw=source(u,m)
    term=tuple((d,y,j)for d,y,j in raw if fits(d,rem))
    start=scaled(lead,k)
    S={(Z3,start):one}
    last=Counter({(Z3,start):1})
    coef=one
    expo=sb*b+k
    for i in range(1,sum(rem)+1):
        coef=coef*(expo+1-i)/i
        if not coef or not last or not term:break
        U=Counter()
        for (d,y),j in last.items():
            for e,v,l in term:
                D=plus(d,e)
                if fits(D,rem):U[D,plus(y,v)]+=j*l
        last=U
        for key,n in U.items():S[key]=S.get(key,0)+coef*n
    return S
@lru_cache(16000)
def outkernel(u,ext,powers,sb,k,rem):
    U=Counter({mask(*e):l for e,l in zip(E,powers)if l})
    U.subtract(ext)
    U.update({32:-k-2,33:-k-2})
    T={(Z3,z):one}
    for I,l in U.items():
        if not l:continue
        F=binparts(u,I,l,sb if I>=32 else 0,rem)
        W=defaultdict(pp)
        for (d,H),j0 in T.items():
            for (e,m0),n in F.items():
                d2=plus(d,e)
                if fits(d2,rem):W[d2,plus(H,m0)]+=j0*n
        T=W
    ans=defaultdict(list)
    for (d,H),q in T.items():
        if q:ans[diff(rem,d)].append((H,q))
    return dict(ans)

@cache
def raw_loop(u,H,U,sl):
    n=len(H)
    R=diff(r,x(2))if u==2 else r
    raw=Counter();base=Counter()
    for i,j,f,d in chord(H):
        nu=plus(eps(n,i),eps(n,j))
        t=diff(plus(U[i],U[j],d),(sl-2,)*3)
        assert min(t)>=0
        lead,sub=source(u,f)
        for g0,h,v in ((Z3,z,1),*sub):
            d=plus(g0,t)
            a=plus(lead,h)
            if u<3:
                a=plus(a,scaled(R,d[u]))
                d=tuple(0 if l==u else k for l,k in enumerate(d))
            if any(d):raw[d,a,nu]+=v
            else:base[i,j,a]+=v
    assert all(q==1 for q in base.values())
    return tuple(base),tuple((d,a,t,w)for (d,a,t),w in raw.items()if w)

@lru_cache(30000)
def inker(u,H,U,sl,L,deg0,rem):
    base,raw=raw_loop(u,H,U,sl)
    raw=tuple(t for t in raw if fits(t[0],rem))
    n=len(H)
    z0=(0,)*n
    start={(Z3,z,z0):1}
    tmp={(Z3,z,z0,L):one}
    for i in range(1,sum(rem)+1):
        nxt=Counter()
        if not raw or not start:break
        for (d,y,t),v in start.items():
            for e,w,a,j in raw:
                D=plus(d,e)
                if fits(D,rem):nxt[D,plus(y,w),plus(t,a)]+=j*v
        for (d,y,t),v in nxt.items():tmp[d,y,t,L+i]=P([Q((-1)**i*v,factorial(i))])
        start=nxt
    S=tuple((t,eps(n,i))for i,t in enumerate(U)if any(t)and fits(t,rem))
    V=defaultdict(pp)
    last={(Z3,z0):1}
    coef=one
    for i in range(sum(rem)+1):
        if not last:break
        nxt=Counter()
        for (e,t0),v in last.items():
            for (d,y,t,l),j in tmp.items():
                if plus(d,e)==rem:V[y,plus(t,t0),l]+=coef*j*v
            for d,a in S:
                if fits(plus(d,e),rem):nxt[plus(d,e),plus(t0,a)]+=v
        last=nxt
        coef*=((2*L-n-deg0-i)-2*b)/(i+1)
    return [(y,t,l,q)for (y,t,l),q in V.items()if q]

@cache
def loopjet(sl,base,a0,L):
    # returns b^2 times the beta integral including Gamma(L-b), and two X powers
    n=len(a0);a0=tuple(a+1 for a in a0)
    if sl==2:
        assert all(k==z for i,j,k in base)
        left={i for i,j,k in base};right={j for i,j,k in base}
        assert len(left)*len(right)==len(base)
        l=sum(a0[j]for j in left);r=sum(a0[j]for j in right)
        N=[(L,-1),(l-L,1),(r-L,1)]+[(i,0)for i in a0]
        D=[(l,0),(r,0),(sum(a0)-2*L,2)]
        return gprod(2,N,D),(0,0),(0,0)
    F={(i,j):k for i,j,k in base}
    assert n in (4,5)
    # The two unscaled beta coordinates are the central ones in the box.
    a,p,q,d,*tail=a0
    N=[];D=[];ex=[]
    if n==5:
        e=tail[0]
        if (0,4) in F:
            if F[0,3]==F[1,3] and F[0,4]==F[1,4]:
                ex.extend(((F[0,3],-d,0),(F[0,4],-e,0)))
                F[0,3]=F[1,3]=z
            else:assert F[0,3]==F[0,4] and F[1,3]==F[1,4]
            N.extend(((d,0),(e,0)));D.append((d+e,0))
            d+=e
        else:
            assert F[1,4]==F[2,4]
            N.append((e,0));L-=e
            ex.append((F[1,4],-e,0))
    ex.extend(((F[0,2],d-L,1),(F[1,3],a-L,1),(F[0,3],L-a-d,-1)))
    N.extend(((L-a,-1),(L-d,-1),(a+d-L,1),(p+a-L,1),(q+d-L,1)))
    D.append((p+q+a+d-2*L,2))
    def shift(m):return tuple(sum(e[k] for e in ex if e[0]==x(m))for k in (1,2))
    return gprod(2,N,D),shift(1),shift(2)

@cache
def bubble(x,y):
    i,s=x;j,t=y
    N=[(1+i,1+s),(1+j,1+t),(-1-i-j,-1-s-t)]
    D=[(-i,-s),(-j,-t),(2+i+j,2+s+t)]
    assert all(n>0 or a for n,a in N),(x,y)
    if any(n<=0 and a==0 for n,a in D):return P([])
    return gprod(1,N,D)

def top(sl):
    from v20input import getlines
    plans=[tuple(bymask(e,tuple(M)))for e,M,R in getlines('RV')]
    out=defaultdict(pp)
    cnt=Counter()
    tm=time.monotonic();prev=-200
    with gzip.open(results/'v20backrad_rvsel.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            i,j,col,Y=json.loads(line)
            a0,ext,H,m,U,S,B,D=plans[i][j]
            if m!=sl:continue
            if len(H)==5 and m==3 and (1,2)!=S:
                # Orient the simplex at the two unscaled vertices.
                H=H[::-1];U=U[::-1];Y=[(d,lap,e,nu[::-1],nb,q)for d,lap,e,nu,nb,q in Y]
            base,_=raw_loop(3,H,U,m)
            if i>prev+100:
                print(i,round(time.monotonic()-tm),cnt,flush=True);prev=i
            for d,lap,e,nu,nb,q in Y:
                if nb>1:continue
                L=len(H)-2-lap
                w=P([0]*nb+[Q(q)])
                for k in range(1,2+int(min(d)>=1)):
                    rem=tuple(t+1-k for t in d)
                    for sb in ([m-5,-1]if m==2 else [m-5]):
                        if sb==-1 and k==2:continue
                        rem0=outkernel(3,ext,tuple(e),sb,k,rem)
                        for gap,raw in rem0.items():
                            for y,t,l,n in inker(3,H,U,m,L,sum(nu),gap):
                                v,xt,yt=loopjet(m,base,plus(nu,t),l)
                                if not v:continue
                                co=jet(w*n*v)
                                if not co:continue
                                for h,q0 in raw:
                                    xx,yy,zz,g,*rest=plus(h,y)
                                    assert not any(rest)and zz==0
                                    for (i0,j0),p in polyXY(g,0,0).items():
                                        f0=bubble(plus(xt,(xx+i0,0)),plus(yt,(yy+j0,0)))
                                        if f0:
                                            out[k,col,sb]+=jet(co*f0*q0)*p
                                            cnt[k,sb]+=1
    res={}
    for c in range(7):
        A=jet(out[2,c,sl-5]*(1-b)/4)
        B=jet(out[1,c,sl-5]*(1-b)/4+(5+5*b)*A)
        C=(out[1,c,-1][1]-out[1,c,sl-5][1])/4 if sl==2 else Q(0)
        res[colors[c]]={'lp':[str(A[i])for i in range(2)],'nlp':[str(B[i])for i in range(2)],'der':str(C)}
    print(res)
    (results/f'v20backrad_rvtop{sl}.json').write_text(json.dumps(res,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    top(int(sys.argv[1]))

