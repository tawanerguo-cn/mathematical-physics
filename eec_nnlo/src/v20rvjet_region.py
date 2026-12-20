"""Leading tensor input for the one-loop triple-collinear region, before measuring the internal pair."""
from v20rvjet_raw import *
from v4loop import load
import gc
R=Ctx.get(('p','q','x','r','y','t','u','v1','v2','v3','v4','D'))
*e,u,a,d,f,g,D=R.gens()
v=(a,d,f,g)
def convert(mask,p):
    return sum(1<<j for j,i in enumerate(p) if mask>>i&1)
def reverse(M):
    return tuple(m^M[-1] for m in M[::-1])
@lru_cache(None)
def index(e,M,h,back):
    p0=tuple(i for i in range(4)if i!=h)
    picks=[]
    for p in permutations(p0):
        p=p+(h,)
        E=tuple(sorted(convert(m,p)for m in e))
        N=tuple(convert(m,p)for m in M)
        if back:N=reverse(N)
        picks.append((N,E,p))
    return min(picks)
@lru_cache(None)
def bases(N):
    m=N[-1]
    A=u+sum(z for j,z in enumerate(v)if m>>j&1)
    A+=sum(s for s,(i,j)in zip(e,edges)if m>>i&1 and m>>j&1)
    B=[-v[j]-sum(s for s,(i,k)in zip(e,edges)if j in (i,k) and m>>(i+k-j)&1) for j in range(4)]
    return [*e,A,*B,D]
def reorder(row,p):
    ind=tuple(edges.index(tuple(sorted((p[i],p[j]))))for i,j in edges)
    return [e[i]for i in ind]+[u]+[v[i]for i in p]+[D]
def total(src,only=None):
    dat=load(files[src]);scale=Q(*dat.get('multiplier',[1,1]))
    result=defaultdict(lambda:0*u)
    hhist=Counter()
    n=0
    for c,E,M,T in dat['rows']:
        if only and c!=only:continue
        if M[-1].bit_count()<2:continue
        n+=1
        P=R.from_dict({tuple(map(int,t[3]if len(t)==4 else t[3:]))+(int(t[2]),):Q(t[0],t[1]) for t in T})
        for h in range(4):
            for I in valid(M,h):
                back=int(cov(M[I[0]],h))
                N,A,p=index(tuple(E),tuple(M),h,back)
                pp=tuple(p.index(i)for i in range(4))
                U=P.compose(*reorder(T,pp))
                if back:U=U.compose(*bases(N))
                cuts=len(M)-len(I)
                # z^(-2+b) <=> hard index H equals #hard factors + #eikonal denominators + 1
                target=sum(x>>3&1 for x in A)+cuts+1
                dct=defaultdict(dict)
                for power,coef in U.terms():
                    delta=int(power[2]+power[4]+power[5]+power[10])-target
                    if delta>=0:dct[delta][power]=coef
                hhist[c,cuts,max(dct,default=-1)]+=1
                for delta,terms in dct.items():
                    result[c,A,N,delta]+=scale*R.from_dict(terms)
    return {k:v for k,v in result.items()if v},hhist,n
def main():
    rows=defaultdict(lambda:0*u)
    t=time.time()
    for src in files:
        J,h,n=total(src)
        print(src,n,len(J),h,round(time.time()-t,1),flush=True)
        for k,x in J.items():rows[k]+=x
        del J;gc.collect()
    rows={k:v for k,v in rows.items()if v}
    print('nonzero',len(rows),Counter((c,m) for c,E,N,m in rows),flush=True)
    bad=[(c,E,N,r,len(x))for (c,E,N,r),x in rows.items()if r]
    print('bad',bad[:10],len(bad),flush=True)
    def packed():
        for (c,E,N,r),poly in sorted(rows.items()):
            yield [c,E,N,r,[[list(map(int,e)),str(w)]for e,w in poly.terms()]]
    save_lines(results/'v20rvjet_region.jsonl.gz',packed())
    print('terms',sum(map(len,rows.values())),flush=True)
if __name__=='__main__':main()

