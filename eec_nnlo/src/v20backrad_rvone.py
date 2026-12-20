"""Two ordered gaps of RV, m=2. The third gap is integrated exactly."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_rvtop import *
from v20backrad_two import rf,beta
from math import comb

def shape(base,nu):
    J=set();W=set()
    for i,j,h in base:
        assert h in (z,r,s),h
        if h!=r:J.add((i,j))
        if h!=z:W.add((i,j))
    A=tuple(j+1 for j in nu)
    def plane(S):return ({i for i,j in S},{j for i,j in S})
    def full(S):
        X,Y=plane(S)
        assert len(S)==len(X)*len(Y)
        return X,Y
    X,Y=plane(J|W)
    assert not X&Y
    def wt(S):return sum(A[j]for j in S)
    def frac(S):
        if not S:return (0,0)
        L,R=full(S)
        if L==X and R==Y:return (1,0)
        if L==X:return wt(R),wt(Y-R)
        assert R==Y
        return wt(L),wt(X-L)
    return (wt(X),wt(Y),sum(A),frac(J),frac(W)),Q(np.prod([factorial(t)for t in nu],dtype=object))

def mon(v):
    p,q=v
    if not q:
        assert p==1
        return ()
    return tuple((p+i-1,(-1)**i*comb(q-1,i)*Q(factorial(p+q-1),factorial(p-1)*factorial(q-1)))for i in range(q))

@cache
def powers(shape0,L):
    l,h,total,J,W=shape0
    N=[(L,-1),(l-L,1),(h-L,1)]
    D=[(l,0),(h,0),(total-2*L,2)]
    def pref(*ints):
        return gprod(2,N+[(i,1)for i in ints],D+[(i+1,1)for i in ints])
    if J==(0,0):return ((-L,1,0,0,pref()),)
    if W==(0,0):return ((0,0,0,0,pref()),)
    if J==W==(1,0):return ((0,0,-L,1,pref()),)
    T=defaultdict(pp)
    def add(m,rec,q,*ints):
        for i in range(m+1):
            f=1+i-L
            v=q*((-1)**(m-i)*comb(m,i))*pref(*ints,f)
            d=-m-1 if rec else m-i
            T[d,0,f,1]+=v
            T[d+(0 if rec else f),0 if rec else 1,0,0]-=v
    if J==(1,0):
        for m,q in mon(W):add(m,1,q)
    elif W==(1,0):
        for m,q in mon(J):add(m,0,q)
    else:
        for m,q in mon(J):
            for n,t in mon(W):
                add(m,0,q*t,m+n+2-L);add(n,1,q*t,m+n+2-L)
    return tuple((*k,v)for k,v in T.items()if v)

@cache
def integrated(shape0,L,r0,p0):
    F=P([]);R=P([])
    for dr,db,dp,dc,q in powers(shape0,L):
        d=r0+dr;p=p0+dp
        F+=q*beta(d,db,-p-d,3-dc-db)
        if d<=0 and not db:R+=q*rf((3-dc)*b-p,-d)*Q((-1)**(-d),factorial(-d))
    return jet(F),jet(R)

def basis(u,k,raw):
    T=defaultdict(pp)
    for (col,h,sh,l),q in raw.items():
        if not q:continue
        x,y,z,g,t,j,r,p,a,c=h
        assert z==t==j==0
        assert x+y+g+a+c==-k or u==2 or u==0
        for (xx,yy),w in polyXY(g,0,0).items():
            if u==2 and x+xx<0 and y+yy>=0:
                T[col,sh,l,'D',x+xx,y+yy,r,p]+=q*w;continue
            for tag,n in reduce(x+xx,y+yy,r,p,a,c).items():T[(col,sh,l,*tag)]+=q*w*n
    return {k:jet(q)for k,q in T.items()if jet(q)}

def compress(only=None,mirror=False):
    plans=[tuple(freeplans(e,tuple(M)))for e,M,R in getlines('RV')]
    out=defaultdict(lambda:defaultdict(pp))
    cnt=Counter();tm=time.monotonic();prev=-200
    with gzip.open(results/'v20backrad_rvfree.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:
            i,j,col,Y=json.loads(line)
            a0,ext,H,u,F,D=plans[i][j]
            if mirror:
                def rev(m):return sum(1<<(3-i)for i in range(4)if (m>>i)&1)
                ext,H,u=tuple(sorted(map(rev,ext))),tuple(map(rev,H)),2-u
                perm=tuple(E.index((3-j,3-i))for i,j in E)
                Y=[(d[::-1],lap,tuple(e[j]for j in perm),nu,nb,q)for d,lap,e,nu,nb,q in Y]
            if only is not None and u!=only:continue
            U=(Z3,)*len(H)
            base,_=raw_loop(u,H,U,2)
            if i>prev+100:
                print(i,round(time.monotonic()-tm),cnt,[len(o)for o in out.values()],flush=True);prev=i
            for d,lap,e,nu,nb,q in Y:
                L=len(H)-2-lap
                w=P([0]*nb+[Q(q)])
                for k in range(1,2+int(min(d[:u]+d[u+1:])>=1)):
                    rem=tuple(t+1-k if j0!=u else 0 for j0,t in enumerate(d))
                    rr=diff(r,x(2))if u==2 else r
                    offset=scaled(rr,k-1-d[u])
                    rem0=outkernel(u,ext,tuple(e),-3,k,rem)
                    for gap,raw in rem0.items():
                        for y,t,l,n in inker(u,H,U,2,L,sum(nu),gap):
                            sh,sc=shape0(base,plus(nu,t))
                            co=jet(w*n*sc)
                            if not co:continue
                            for h,q0 in raw:
                                out[u,k][col,plus(h,y,offset),sh,l]+=jet(co*q0)
                                cnt[u,k]+=1
    mark="m" if mirror else ""
    for (u,k),T in out.items():
        raw=basis(u,k,T)
        rec=[[key,[str(q[0]),str(q[1])]]for key,q in raw.items()]
        (results/f'v20backrad_rvone{mark}_{u}_{k}.json').write_text(json.dumps(rec,separators=(',',':'))+'\n',encoding='utf8')
        print('raw',u,k,len(T),len(raw),flush=True)
shape0=lru_cache(50000)(shape)
def read(u,k,mark=""):
    for key,val in json.loads((results/f'v20backrad_rvone{mark}_{u}_{k}.json').read_text()):
        col,(l,h,t,A,B),L,*tag=key
        yield col,(l,h,t,tuple(A),tuple(B)),L,tag,P(list(map(Q,val)))
def finish(mark=""):
    D=defaultdict(pp)
    for u in (0,1,2):
        for k in (2,1):
            for col,sh,L,(tag,x,y,r,p),q in read(u,k,mark):
                if u==1:
                    B=powers(sh,L)
                    assert len(B)==1 and B[0][:4]==(0,0,0,0)
                    v=inner(tag,x,y,r,p,False)[0]*B[0][-1]
                else:
                    F,R=integrated(sh,L,r,p)
                    v=P([])if tag=='D'else F*innerG(-x,-y)
                    if u==2:v+=dg(x,y)*R
                D[u,k,col]-=jet(q*v*(1-b)/2)
            print(u,k,[str(D[u,k,c])for c in range(7)])
    der=json.loads((results/'v20backrad_rvtop2.json').read_text())
    out={}
    for c in range(7):
        A=jet(sum(D[u,2,c]for u in range(3)))
        B=jet(sum(D[u,1,c]for u in range(3))+(5+5*b)*A+Q(der[colors[c]]['der'])*b)
        out[colors[c]]={'lp':[str(A[i])for i in range(2)],'nlp':[str(B[i])for i in range(2)]}
    print(out)
    (results/f'v20backrad_rvone{mark}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:compress();finish()
    elif sys.argv[1]=='finish':finish()
    elif sys.argv[1]=='mirror':compress(mirror=True);finish('m')
    else:compress(int(sys.argv[1]))

