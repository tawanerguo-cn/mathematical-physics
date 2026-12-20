"""Batched pole reduction using an interleaved Taylor/colour row index."""
from v20rhard_batch import *
from v20jthirteen_fast import canonical
from v20raypush import jump
import psutil
_process=psutil.Process()
def memory_guard():
    rss=_process.memory_info().rss//1048576
    if rss>580:
        trace('memory-guard',rss)
        raise DenseStage(('resident MiB',rss))
def scale(A,c):return A if c==1 else -A if c==-1 else A*c
def add0(S,k,M):
    if not M:return
    S[k]=S[k]+M if k in S else M
class DenseStage(Exception):
    pass
def trace(*row):
    if os.environ.get('RHARD_TRACE'):
        import psutil
        with (results/'v20rhard_trace.jsonl').open('a',encoding='utf8')as f:
            f.write(json.dumps([time.time(),psutil.Process().memory_info().rss//1048576,*row])+'\n')
def inverse_b(W,m,nc,N):
    """Reduce the pole inverse by the minimal polynomial on the incoming rows."""
    if not W:return [(jump(nc,(N+1)*nc)*Q(1,m),None)]
    n=W.nrows()
    if n==1:mod=Poly([-W[0,0],1])
    elif n<=32:mod=W.minpoly()
    else:return None
    if mod.degree()>=N:return None
    B=[zero((N+1)*nc)for _ in range(mod.degree())]
    g=Poly([Q(1,m)]);t=Poly([0,Q(-1,m)])
    for k in range(1,N+1):
        jump0=jump(k*nc,(N+1)*nc)
        for j,x in enumerate(g.coeffs()):
            if x:B[j]+=scale(jump0,x)
        g=(g*t)%mod
    return [(v,None if not j else W**j)for j,v in enumerate(B)if v]
def transfer(tab,L,N,nc,show=False,compact_fn=None):
    cap=(N+1)*nc
    R=Reduction(L,N)
    b=jump(nc,cap)
    tasks=defaultdict(dict);out={}
    def fractions(pol):
        r=R.one
        for k,x in zip(pol,R.powers):
            if k:r=mul(r,power(x,k))
        return tuple((i,n,*mul(r,t))for i,n,t in R.frac(pol))
    split0=lru_cache(None)(fractions)
    count=0;partial_cap=13000000
    for d,a in tab.items():
        if count%400==0:memory_guard()
        if a:
            k=tuple(d[i]if i is not None else 0 for i in R.act)
            coef={1:a};lst=split0(k)
            hold=[0]*R.y.n
            for v,t in R.hold:hold[t]=d[v]
            for i,n,c,p in lst:
                if c not in coef:coef[c]=scale(a,c)
                add0(tasks[i,n],plus(p,hold),coef[c])
        count+=1
        if count%500==0 and sum(map(len,tasks.values()))*cap*L.n>partial_cap:
            if compact_fn is not None:
                for label,Y in list(tasks.items()):
                    if len(Y)>200:tasks[label]=compact_fn(Y,R.y.keys,len(L.order)-1)
            if sum(map(len,tasks.values()))*cap*L.n>partial_cap*0.92:
                trace('dense',L.j,nc,count,len(tab))
                raise DenseStage((L.j,nc,count))
    split0.cache_clear()
    partial=sum(map(len,tasks.values()))
    if show:print('split',partial,flush=True)
    trace('split',L.j,nc,N,L.n,partial)
    def compact(Y):
        if compact_fn is not None and len(Y)>80:
            return compact_fn(Y,R.y.keys,len(L.order)-1)
        if len(L.order)==2 and len(Y)>35:return canonical(Y,R.y.keys)
        return Y
    while True:
        work=[(i,n)for i,n in tasks if n!=-1]
        if not work:break
        i,n=max(work,key=lambda t:abs(t[1]+1))
        m=n+1
        ends={}
        if i:
            c,v=power(R.delta[0,i],m)
            add0(ends,(v,0),R.H0*(-c))
        else:
            for (v,a),P in R.ends(n>=0,abs(m),0).items():
                if a<=N:add0(ends,(v,a),P if n>=0 else -P)
        terms=[]
        for j,F in enumerate(L.M):
            if i==j or not F:continue
            d=[0]*R.s;d[i]=m;d[j]=-1
            entries=[]
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                entries.append((a,u,-c,r))
            if entries:terms.append((F,entries))
        W=L.right if n>=0 else L.M[i]
        pref=Q(1,m)
        work0=compact(tasks.pop((i,n)))
        sol=inverse_b(W,m,nc,N)if L.n==1 or not W or len(work0)>20 else None
        for num0,(v,y)in enumerate(work0.items()):
            if num0%350==0:memory_guard()
            if not y:continue
            if sol is not None:
                G=sol[0][0]*y
                for op,M in sol[1:]:
                    z=op*y
                    if z:G+=z*M
            else:
                G=scale(b*y,pref)
                z=G
                for h in range(N-1):
                    z=b*z
                    if not z:break
                    z=scale(z*W,-pref)
                    if not z:break
                    G+=z
            if not G:continue
            for (v0,k),P in ends.items():
                if P:add0(out,plus(v,v0),(jump(k*nc,cap)*G if k else G)*P)
            for F,entries in terms:
                A=G*F
                if not A:continue
                for a,u,c,r in entries:add0(tasks[a,u],plus(v,r),scale(A,c))
    for (i,n),group0 in tasks.items():
        assert n==-1
        for num0,(v,x)in enumerate(compact(group0).items()):
            if num0%350==0:memory_guard()
            if x:add0(out,v,x*R.E[i])
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    return {k:v for k,v in out.items()if v},partial
def runbranch(D,S,s,order,fused,show=False,transport=transfer):
    t0=time.monotonic()
    order=tuple(order);N=len(order)+s;assert N<=8
    base,combos=quotient(S)
    if not base:return {},[]
    Z=mzv(N);C=Z.base
    nc=len(base);ids=tuple(base)
    A=defaultdict(lambda:zero((N+1)*nc,1))
    for m,c in enumerate(ids):
        for k,v in base[c].items():
            for i in range(min(len(v),N+1)):A[k][i*nc+m,0]=v[i]
    A={k:v for k,v in A.items()if v}
    if show:print('matrix',len(A),len(S),nc,order,s,flush=True)
    profile=[]
    for i,j in enumerate(order):
        memory_guard()
        if not A:return {},profile
        # No negative b shifts occur after multiplying each integral by b.
        if i and N>0:
            skip=0
            for q in range(N):
                if any(M[a,k]for M in A.values()for a in range(nc*q,nc*(q+1))for k in range(M.ncols())):break
                skip+=1
            if skip:
                idx=range(nc*skip,(N+1)*nc)
                A={v:rows(y,idx)for v,y in A.items()}
                N-=skip;Z=mzv(N);C=columns(C,range(Z.r))
                if not C:return {},profile
        trace('stage',j,nc,N,C.nrows(),len(A))
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        trace('rank',j,C.nrows())
        A,parts=transport(A,L,N,nc,show=show)
        memory_guard()
        record=(L.n,L.s,C.nrows(),parts,len(A))
        profile.append(record)
        trace('out',j,len(A))
        if show:print(j,record,round(time.monotonic()-t0,2),flush=True)
    V=sum(A.values(),zero((N+1)*nc,C.nrows()))
    P={c:coefficients(rows(V,range(m,V.nrows(),nc)),C,Z,N)for m,c in enumerate(ids)}
    H={}
    for c,row in combos.items():
        W=[sum((sy.Rational(str(a))*P[u][i]for u,a in row.items()),sy.S.Zero)for i in range(N+1)]
        if fused:
            J=correction(N)
            W=[sum(W[k]*J[t-k]for k in range(t+1))for t in range(N+1)]
        H[c]={j-N:sy.expand(v)for j,v in enumerate(W)if sy.expand(v)}
    return H,profile
def path(key):return results/f'v20rhard_batch_{key}.json'
def cautious(D,S,s,order,fused,show=False,transport=transfer):
    if len(S)>3 and len(order)>=6 and sum(map(len,S.values()))>=3500:
        trace('early-split',len(S))
    else:
        try:return runbranch(D,S,s,order,fused,show,transport)
        except DenseStage:
            if len(S)<=1:raise
            trace('split-colours',len(S))
    gc.collect();out={};prof=[]
    for z in (0,1):
        subset={k:S[k]for k in sorted(S)[z::2]}
        row,T=cautious(D,subset,s,order,fused,show,transport)
        out.update(row);prof.extend(T)
    return out,prof
def compute(key,raw,info,show=False,transport=transfer):
    t0=time.monotonic()
    X=source(key,raw)
    o=orbits()[key];H=defaultdict(lambda:defaultdict(int));branches=[]
    for m,plan in enumerate(o['modes']):
        D,S,s,order,fused=precompute(key,X,m)
        ans,prof=cautious(D,S,s,order,fused,show,transport)
        for c,row in ans.items():
            for j,v in row.items():H[c][j]+=v
        branches.append(dict(plan=plan,fused=fused,explicit=s,profile=prof))
    out={str(c):{str(j):str(sy.expand(v))for j,v in sorted(G.items())if sy.expand(v)}for c,G in sorted(H.items())}
    return dict(key=key,seed=o['seed'],gauge=o['gauge'],members=info,branches=branches,b=out,seconds=round(time.monotonic()-t0,3))
def run(keys=None,high=1000,show=False,transport=transfer):
    O=orbits()
    if keys is None:keys=sorted((k for k,v in O.items()if v['cost']<=high and not path(k).exists()),key=lambda k:(O[k]['cost'],k))
    start=time.monotonic()
    R,I=prepare(keys)
    print('batch',len(keys),sum(len(t)for t in I.values()),round(time.monotonic()-start,1),flush=True)
    for n,k in enumerate(keys):
        z=compute(k,R.pop(k),I[k],show,transport)
        p=path(k);tmp=p.with_suffix('.part')
        tmp.write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='utf8')
        os.replace(tmp,p)
        print(n,k,len(z['members']),len(z['b']),z['seconds'],round(time.monotonic()-start,1),flush=True)
        if n%4==3:cacheclear();gc.collect()
if __name__=='__main__':
    x=sys.argv[1:]
    if x and x[0]=='up':run(high=int(x[1]))
    else:run(list(map(int,x)),show=True)
