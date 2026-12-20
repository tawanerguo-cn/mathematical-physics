"""Tangential constants at sqrt(1-z)=0. F and K slots of the original VV."""
from v20vseries_half import *
from v20vseries_build import letters,mult,source,FACT,RES
from flint import fmpq_poly as P,fmpq
import gzip,json,time

@lru_cache(None)
def hg(i,j,h,g):
    # Scales S_1 << S_0 << S_2, 1-S2 ~ S0. Strictly sequential limits.
    if i!=2:
        rep=[1,0,2]
        return anchor_hg((rep[i],rep[j],3-rep[i]-rep[j]),h,g)
    if h:return {}
    ret={}
    for a in range(len(g)+1):
        if a and (j==1 or g[a-1]not in (1,2)):break
        A={}
        for w in product(*[((0,)if u==1 else (0,1))for u in g[:a]]):
            plus(A,mzv(w),(-1)**w.count(0))
        if not A:continue
        for b in range(a,len(g)+1):
            if set(g[b:])-{0,3}:continue
            B=mzv(tuple(int(u in (1,2))for u in g[a:b]))
            C=anchor_hg((1,0,2),(),g[b:])
            plus(ret,mul(A,mul(B,C)))
    return ret
def initial(kind,item):
    if kind.startswith('qqg'):
        return hg(int(kind[3]),int(kind[4]),*map(tuple,item))
    if kind=='ggg':return anchor0(kind,item)
    # The small-angle ordering is recovered by swapping slots 0,1.
    v=one
    for a in item:
        if a<3:return {}
        i,j,n=decode(a)
        if i==1 or (i==0 and j==2) or n%2:return {}
        v=mul(v,scale(Z2,-1)if n==2 else scale(Z4,Q(-7,4)))
    return v

@lru_cache(None)
def bulk(kind):
    edges=vv._plans()[0][kind]
    B=[];src=[]
    for i,item in enumerate(vv.archive()['bases'][kind]['basis']):
        T={():initial(kind,item)}
        for j,a,c in edges[i]:
            for w,v in src[j].items():
                plus(T.setdefault((int(a!=0),)+w,{}),v,c)
        T={w:v for w,v in T.items()if v};src.append(T)
        v={};u={}
        for w,g in T.items():
            plus(v,mul(mzv(w),g))
            plus(u,mul(mzv((1,)+w),g))
        B.append((v,u))
    return B

def put(t,key,v,g):
    if v:plus(t.setdefault(key,{}),v,g)
@lru_cache(None)
def constants(kind):
    ed=vv._plans()[0][kind]
    V=[];out={}
    for i,(base,bound) in enumerate(bulk(kind)):
        E={():base}
        assert {j:c for j,a,c in ed[i]if a==3}=={j:c for j,a,c in ed[i]if a==4}
        for j,a,c in ed[i]:
            if not a:continue
            for w,v in V[j].items():
                put(E,(0,)+w,v,-c)
                if a==3:put(E,(1,)+w,v,c)
        E={w:v for w,v in E.items()if v};V.append(E)
        G={():bound}if bound else {}
        for w,v in E.items():
            if w and not any(w):continue
            put(G,(0,)+w,v,-1)
        F=G.copy()
        for w,v in E.items():
            put(F,(1,)+w,v,Q(1,2))
            put(F,(2,)+w,v,1)
        for a,A in enumerate((E,G,G,F,F)):
            for k,l in ((0,0),(1,0),(0,1),(2,0)):
                t={}
                for w,v in A.items():
                    if (w and not any(w)) or not v or max(map(len,v))+len(w)+2*k+3*l>5:continue
                    if k:v=scale(mul(v,Z2 if k==1 else Z22),6**k)
                    if l:v=mul(v,Z3)
                    for j,c in normal(v).items():
                        assert isinstance(j,int)
                        t[j,w]=fmpq(str(c))
                if t:out[a,i,k,l]=t
    return out
def emit(kind,s,rhs,out):
    A=letters(kind);C=constants(kind)
    def visit(w,rhs,f):
        if not rhs:return
        nxt=[defaultdict(P)for _ in range(4)]
        for key,p in rhs.items():
            if not p:continue
            a,i,k,l=key
            for (j,v),d in C.get(key,{}).items():
                # K3 and K4 are complex conjugates at the tangent.
                h=(f+((1 if a==3 else -1)if v and v[0]==2 else 0))%4
                if h==0:out[w,j,v]+=p*d
                if h==2:out[w,j,v]-=p*d
            for b,i0,r,c in A[a,i]:
                nxt[r][b,i0,k,l]+=p*c
        for r,t in enumerate(nxt):
            if t:visit(w+(r,),t,f+int(r==3))
    visit((),rhs,s)
def collect():
    st=time.monotonic()
    total=defaultdict(lambda:defaultdict(P))
    for kind,n,ch,rec in vv.archive()['rows']:
        p=defaultdict(P)
        for s,rhs in enumerate(source(kind,n,ch,rec)):emit(kind,s,rhs,p)
        factors=([(ch,1)]if kind=='operator' else [('S',1)]if kind=='ggg' else FACT[ch])
        for col,f in factors:
            for v,t in p.items():
                if t:total[n,col][v]+=f*t
        if ch in ('S','ggg'):print(kind,ch,len(p),round(time.monotonic()-st,2),flush=True)
    return {k:{v:t for v,t in r.items()if t}for k,r in total.items()}
def save(out):
    h=[[*k,[[w,j,v,list(map(str,p.coeffs()))]for (w,j,v),p in row.items()]]for k,row in out.items()]
    (RES/'v20backvv_raw.json.gz').write_bytes(gzip.compress(json.dumps(h,separators=(',',':')).encode(),mtime=0))
def load():
    r=json.loads(gzip.decompress((RES/'v20backvv_raw.json.gz').read_bytes()))
    return {(n,c):{(tuple(w),j,tuple(v)):P([fmpq(k)for k in p])for w,j,v,p in row}for n,c,row in r}
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
    p=collect()
    save(p)
    print(Counter((j,v)for row in p.values()for w,j,v in row if v and v[0]==2))
    print(Counter((j,len(v))for row in p.values()for w,j,v in row))

