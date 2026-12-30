"""Independent beta moments and high-degree source checks for the RR generating function."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from v20rhardgen_rec import *
from v20rhardgen_fan import fanfile
from time import monotonic
import v20rhard_eval as old
out=results/'v20rhardgen_check.json'
def direct(T,L,R,lam,n):
    """Expand K^(-lambda) before either side is integrated: both moment simplices."""
    D,p,U,V,C=T
    def w(y):return y[1]/y[0]
    A=[[w(p)]+list(map(w,V))]+[[w(u)]+list(map(w,row))for u,row in zip(U,C)]
    P=(lam-sum(L),*L);Q0=(lam-sum(R),*R)
    i0=(0,)*(len(P)+len(Q0))
    # State already includes rising factorials from both independent simplices.
    terms={(i0):Q(1)};res=[Q(1)]
    for k in range(n):
        t=defaultdict(Q)
        z=-(k+1)*(lam+k)
        for e,c in terms.items():
            for i,a in enumerate(P):
                for j,b in enumerate(Q0):
                    v=list(e);v[i]+=1;v[j+len(P)]+=1
                    t[tuple(v)]+=c*A[i][j]*(a+e[i])*(b+e[len(P)+j])/z
        terms=t
        res.append(sum(t.values()))
    return Poly(res)
def exact():
    start=monotonic();digest=sha256();hist=Counter();seen=Counter();samples=[];cnt=0;cntz=0
    for g in data():
        i=g['id'];p=match(g['masks'])
        for j,k in enumerate(kernels(p)):
            L,R=k['l'],k['r'];T=block(p,k,*sample(p))
            n=3
            if j==0 and i in (3,29,189,208,253,258,401,612,628):n=9 if i in (253,258,401)else 13
            lam=Q(23,5)-p['k']
            info={};t=jet(T,L,R,lam,n,info);alt=direct(T,L,R,lam,n)
            assert t==alt,(i,j,k,t,alt)
            if n>3 or i%17==0:
                # Independent original x integral after Pfaff: triangular coefficient map.
                J=Q(31,5);w=angularjet(T,L,R,lam,J,n)
                rising=lambda a,d:prod((a+i for i in range(d)),start=Q(1))
                for q in range(n+1):
                    v=sum(alt[h]*rising(lam,h)*rising(lam+h,q-h)**2/factorial(q-h)for h in range(q+1))/rising(lam+J,q)
                    assert v==w[q],(i,j,q,v,w[q])
                    cntz+=1
            h=sha256(str(t).encode()).hexdigest()
            digest.update(h.encode())
            hist[n]+=1;cnt+=n+1
            rank=1+sum(info.values())
            seen[rank]+=1
            if n>3:samples.append(dict(group=i,term=j,order=n,l=L,r=R,hash=h,periods=info))
        if i%100==99:print(i,cnt,round(monotonic()-start,2),flush=True)
    return dict(matched_terms=sum(hist.values()),orders=hist,coefficients=cnt,z_coefficients=cntz,digest=digest.hexdigest(),period_counts=seen,examples=samples)
def cutoff():
    g=json.loads(fanfile.read_text(encoding='utf8'))
    ids=set(g['classes']['zero']);degree={};hist=Counter();rows=0
    for i,e,T in old.data(ids):
        V=old.scaled(tuple(a for a in e if a!=3),4)[-1]
        assert old.ZERO not in V
        @lru_cache(None)
        def bound(m):
            return max([0]+[1+bound(old.sub(m,h))for h in V if all(a>=b for a,b in zip(m,h))])
        Qs=defaultdict(list)
        for c,j,m,p,q in T:Qs[c].append(bound(tuple(map(int,m)))-e.count(3))
        maxes={c:max(t)for c,t in Qs.items()}
        degree[i]=maxes;hist[max(maxes.values())]+=1;rows+=len(T)
        bound.cache_clear()
    assert set(degree)==ids
    return dict(max_x_by_color=degree,histogram=hist,records=rows)
def main():
    t=exact();q=cutoff()
    payload=dict(plan_sha256=sha(target),fan_sha256=sha(fanfile),exact=t,truncated=q)
    save(out,payload)
    print(t['coefficients'],t['period_counts'],q['histogram'],flush=True)
if __name__=='__main__':main()
