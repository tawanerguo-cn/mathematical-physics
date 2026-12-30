"""Adjoint complex of one-ray RV Taylor/source coefficients, merged before differentiation."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67int import *
from v20backrv_jet import zero,le,minus
def push(f,V,j,rows,n,cap,verbose=False):
    if cap<0 or not rows:return (),(),{}
    v=V[j];assert v[0]==0 and v[1]<0
    cols=[0]+list(range(2,len(v)))
    R=Ctx.get(tuple('t'+str(i)for i in cols));null=R.constant(0)
    a0=(1,3+n)+f.base[2:];goal=-int(v@np.array(a0))
    power=tuple(-t for t in f.power);rate=tuple(-t for t in f.rate)
    J=source(f);letters=[];leads=[];D=[];inc=[]
    for i,table in enumerate(J):
        low=int((v@table[zero][0].T).min());D.append(low);goal-=power[i]*low
        for m,(p,w)in table.items():
            T=defaultdict(Counter)
            for q,c,g in zip(p,w,(v@p.T-low).tolist()):
                T[g][tuple(int(q[u])for u in cols)]+=c
            for s,U in T.items():
                y=R.from_dict(dict(U))
                if any(m):letters.append((m,s,i,y))
                elif not s:leads.append(y)
                else:inc.append((s,i,y))
    assert len(leads)==5 and leads[1]==1 and leads[2]==1
    @lru_cache(None)
    def ways(m):
        if not any(m):return []
        z=next(i for i,t in enumerate(m)if t)
        return [(minus(m,a),s,i,y,Q(a[z],m[z]))for a,s,i,y in letters if a[z]and le(a,m)]
    @lru_cache(None)
    def floor(m):
        if not any(m):return 0
        return min(floor(w)+s for w,s,i,y,c in ways(m))
    @lru_cache(None)
    def edges(m,t):
        if any(m):
            return [(w,t-s,i,y,c)for w,s,i,y,c in ways(m)if floor(w)<=t-s]
        return [(zero,t-s,i,y,Q(s,t))for s,i,y in inc if s<=t]
    def add(L,k,p):
        if not p:return
        if k in L:L[k]=L[k]+p
        else:L[k]=p
    # Homogenize H before expanding the other factors. Only Taylor grades demanded by
    # this source are generated. This keeps high powers of the leading K out of caches.
    H=max((ell for c,r,m,u,ell,q in rows if r<=cap),default=0)
    H0=leads[4];higher=[(s,y)for s,i,y in inc if i==4]
    @lru_cache(None)
    def shift(h,t):
        if not h:return R.constant(1) if not t else null
        return H0*shift(h-1,t)+sum((y*shift(h-1,t-s)for s,y in higher if s<=t),null)
    p0=power[:-1]+(power[-1]-H,)
    states=defaultdict(dict)
    for c,r,m,u,ell,q in rows:
        if r>cap:continue
        t=goal-int(np.array(u)@v[-len(u):])+D[4]*ell
        if t<floor(m):continue
        a=(0,)*(f.n-len(u))+u
        p=R.from_dict({tuple(a[k]for k in cols):q*Q((-1)**sum(m)*prod(factorial(i)for i in m),f.normalizer)})
        for h in range(t-floor(m)+1):
            add(states[sum(m),t-h],(c,m,p0,r),p*shift(H-ell,h))
    result=defaultdict(dict)
    while states:
        level,t=max(states)
        block=states.pop((level,t))
        if verbose:print(level,t,len(block),sum(len(v)for v in block.values()),usage(),flush=True)
        for (c,m,P,r),a in block.items():
            if not a:continue
            if level==t==0:
                add(result[c,r],(P[3],P[4]),a)
                continue
            for q,g,i,y,w in edges(m,t):
                u=P[:i]+(P[i]-1,)+P[i+1:]
                if not P[i]and r==cap:continue
                z=a*y*w;h0=states[sum(q),g]
                if P[i]:add(h0,(c,q,u,r),z*P[i])
                if r<cap:add(h0,(c,q,u,r+1),z*rate[i])
    out={};base=R.from_dict({tuple(a0[u]for u in cols):1})
    for key,U in result.items():
        active={k:a for k,a in U.items()if a}
        if not active:continue
        k0,h0=map(min,zip(*active))
        z=sum((a*leads[3]**(k-k0)*leads[4]**(h-h0)for (k,h),a in active.items()),null)
        if z:out[key]=(z*base,(-1,0,0,k0,h0))
    edges.cache_clear();ways.cache_clear();floor.cache_clear();shift.cache_clear()
    return cols,leads,out
def trial(ids):
    start=time.perf_counter()
    for i,j,m,l,h,L in read():
        if (i,j)not in ids:continue
        f,V=mfamily('RV',i)
        for n in range(l,1):
            for c in sorted({t[0]for t in L}):
                s=[t for t in L if t[0]==c]
                if not s:continue
                cols,P,R=push(f,V,j,s,n,h-int(n<0))
                print(i,j,n,c,[len(p[0])for p in R.values()],round(time.perf_counter()-start,2),usage(),flush=True)
                del R;gc.collect()
if __name__=='__main__':trial({(33,2),(33,5),(37,6),(92,11),(239,15),(243,14),(524,15)})
