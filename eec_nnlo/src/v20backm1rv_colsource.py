"""Projective collinear-loop sources for Res_(chi_X=-1), summed over both detectors."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(865)
from v20backm1rv_face import *
def backward(H):return tuple(m^H[-1]for m in H[::-1])
def cross(m):return (m&3)|((m&4)<<1)|((m&8)>>1)
def exchange(p):
    u,y,t,h,c,f=p
    return u,y,h,t,f,c
def jobs(e,M):
    for side in (0,1):
        H=tuple(change(m,side)for m in M)
        p=(0,2,2,0,0,0,0,0)
        for m in e:p=minus(p,D[change(m,side)])
        cand=[]
        for rev in (0,1):
            U=H if not rev else backward(H)
            for sw in (0,1):
                V=U if not sw else tuple(map(cross,U))
                if not H[-1]&1:
                    cand.append((V,rev,sw))
                else:
                    aa=cls(V)[0]
                    if (V[-1]^V[len(aa)]).bit_count()<2:continue
                    if -p[0]+len(M)-len(aa)<3:continue
                    cand.append((V,rev,sw))
        groups=()
        if cand:
            if not H[-1]&1:groups=[min(cand)]
            else:groups=[min(it)for rev in (0,1)if(it:=[z for z in cand if z[1]==rev])]
        for V,rev,sw in groups:
            n=len(cls(V)[0])if V[-1]&1 else 0
            yield side,V,n,rev,sw,p
@cache
def neg_rate(m):
    out=ONE
    for j in range(m):out*=((2*B+j)/Q(j+1))
    return out
@cache0(10000)
def regular(a,c,d,r):
    out={}
    for i in range(r+1):
        p,w=xyz(a,c,d,r-i)
        if w:add_frac(out,None,p,w*neg_rate(i))
    return out.get(None,(Z,ZERO))
def source(i):
    e,M,rows=ker.routes('RV')[i]
    plan=tuple(jobs(e,M))
    if not plan:return {}
    f=object.__new__(ker.Family);f.e=e;f.M=M;f.rows=rows
    raw=defaultdict(P);N=len(M)
    for c,j,a,nu,n,w in f.loop_terms():
        if j>5:continue
        L=N-2-(n-sum(nu))//2
        for side,H,k,rev,sw,p in plan:
            v=nu[::-1]if rev else nu
            r=-1-p[0]+L-k-sum(v[:k])
            if r<0:continue
            x=a[1]+a[2]+a[5]if side else a[3]+a[4]+a[5]
            if x>r:continue
            _,g,*d=plus(p,num(side,a))
            d=exchange(d)if sw else tuple(d)
            key=H,c,L,v,r-x,g,d
            u=raw[key];u[j]=u[j]+w
    out=defaultdict(dict)
    for (H,c,L,v,r,g,p),w in raw.items():
        if not w:continue
        a=fpoly(w)
        for m in range(r+1):
            d,q=regular(g,*p[-2:],r-m)
            if q:add_frac(out[H],(c,L,v,m),plus(p,d),a*q)
    return out
def payload(D):
    for H,V in sorted(D.items()):
        yield list(H),pack(V)
def path(i,j):return DST/f'col_{i}_{j}.jsonl.gz'
def build(i,j):
    start=time.monotonic()
    D=defaultdict(dict)
    for h in range(i,j):
        for H,G in source(h).items():
            for k,(p,w)in G.items():add_frac(D[H],k,p,w)
        if not (h+1)%20:print(h+1,len(D),sum(len(L)for L in D.values()),round(time.monotonic()-start,2),usage(),flush=True)
    save_lines(path(i,j),payload(D))
    print('saved',i,j,len(D),sum(len(L)for L in D.values()),round(time.monotonic()-start,2),usage(),flush=True)
def readblock(i,j):
    with gzip.open(path(i,j),'rt',encoding='utf8')as inp:
        for row in inp:
            H,P=json.loads(row)
            V={}
            for (c,L,v,r),p,w in P:
                V[c,L,tuple(v),r]=tuple(p),CTX.from_dict({tuple(j):Q(q)for j,q in w})
            yield tuple(H),V
def batches():
    for i in range(0,1016,40):yield i,min(i+40,1016)
def main():
    DST.mkdir(parents=True,exist_ok=True)
    for i,j in batches():
        if not path(i,j).exists():build(i,j)
if __name__=='__main__':main()
