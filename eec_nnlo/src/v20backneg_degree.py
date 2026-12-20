"""Integer degree audit of measured-leg soft rays in the negative-twist fan."""
from v20backneg_fan import *
if __name__=='__main__':install(865)
from v20kernel import raw_loop,perms,unpack,edge_relabel
def selected():
    extra=json.loads((results/'v20backneg_fan.json').read_text(encoding='utf8'))['extra']
    rays=defaultdict(set)
    for H,k,A,U in extra:
        for a,u in zip(A,U):
            if sum(i*j for i,j in zip(a,k)):rays[tuple(H)].add((tuple(k),tuple(a),tuple(u)))
    return rays
def weights(k,a):
    D={m:sum(a[h]for h,i in enumerate(SLOTS)if ((2,3,5)[h]if h<2 and k[h]else i)in INDEX[m])for m in MASK}
    return {m:min(x for j,x in D.items()if j&m==j)for m in INDEX}
@lru_cache(32768)
def degree(M,rev,U,d,r,E):
    q=M[-1]if rev else 0
    L=[min((u for m,u in zip(M,U)if (m^q)&1<<j),default=100)for j in range(4)]
    Z=min(v+L[i]+L[j]for v,(i,j)in zip(d,edges))
    Y=[min(v+L[i+j-h]for v,(i,j)in zip(d,edges)if h==i or h==j)for h in range(4)]
    @cache
    def lower(P):
        x,*h=P
        lo=x*min(Z,r)+sum(i*w for i,w in zip(h,Y))
        if x:lo=min(lo,x*min(Z,r)+lower((0,*h)))
        else:
            for v,(i,j)in zip(d,edges):
                if h[i]and h[j]:
                    t=list(h);t[i]-=1;t[j]-=1
                    lo=min(lo,v+r+lower((0,*t)))
        return lo
    return lower(E)
@lru_cache(256)
def terms(src,idx,pi):
    raw=raw_loop(src)['rows'][idx][-1]
    p=perms[pi]
    ind=edge_relabel(p)
    P=tuple(p.index(i)for i in range(4))
    I=tuple(ind.index(i) for i in range(6))
    records=set()
    for r in raw:
        w,d,x,E=unpack(r)
        a=tuple(x[i]for i in I)
        W=(E[0],)+tuple(E[1+i]for i in P)
        records.add((a,W))
    return tuple(records)
def run():
    rays=selected();cnt=Counter();hit=set();seen=set()
    vals={};t0=time.monotonic()
    for i,(ext,M,T)in enumerate(getlines('RV')):
        for s in (0,1):
            H=tuple(move(m,FLIP[s])for m in M)
            for k,a,u in rays[H]:
                r=sum(a)+sum(x*y for x,y in zip(a,k))
                W=weights(k,a)
                d=tuple(W[move(m,FLIP[s])]for m in MASK)
                t=r*-(len(H)-2)+sum(a)+2*sum(x*y for x,y in zip(a,k))+sum(u)-sum(W[move(m,FLIP[s])]for m in ext)
                if t>0:cnt[t]+=1;continue
                v={}
                for src,j,p,rev,c in T:
                    for e,y in terms(src,j,p):
                        if (rev,y)not in v:v[rev,y]=degree(tuple(M),rev,u,d,r,y)
                        J=t+sum(x*z for x,z in zip(e,d))+v[rev,y]
                        key=i,s,k,a,u
                        vals[key]=min(vals.get(key,999),J)
                        if J<=0:hit.add((i,s,k,a,u,c))
                cnt[vals[i,s,k,a,u]]+=1
    ans=dict(checked=sum(cnt.values()),lower=cnt,bad=sorted(hit))
    print('elapsed',round(time.monotonic()-t0),usage(),cnt,len(hit),list(sorted(hit))[:5],flush=True)
    (results/'v20backneg_degree.json').write_text(json.dumps(ans,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()

