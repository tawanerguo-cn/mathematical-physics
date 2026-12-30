"""Taylor-regular simplex IBP for the one-triple contribution."""
from v20jetone import *
from flint import fmpq_mat as Mat
import gzip,json
def reduce_one(arg,table,cap=7,point=None):
    ctx.cap=max(ctx.cap,cap)
    def blank():return Rat([],prec=cap)if point is None else Q(0)
    def active(v):return bool(v.coeffs())if point is None else bool(v)
    one=Rat([1],prec=cap)if point is None else Q(1)
    MM=[[Mat([[int(x) for x in row]for row in m.tolist()])for m in M]for M in systems(arg)]
    d=MM[0][0].nrows()
    @lru_cache(None)
    def matrix(mode,i,n):
        M=MM[mode];size=M[0].nrows()
        W=M[i]if n<0 else sum(M,Mat(size,size))
        out=defaultdict(list)
        if point is not None:
            I=Mat([[int(j==k)for j in range(size)]for k in range(size)])
            U=(I*(n+1)+W*point).inv()*(-point)
            for l,E in enumerate(M):
                if i==l:continue
                A=U*E
                for a in range(size):
                    for b in range(size):
                        if A[a,b]:out[a].append((l,b,A[a,b]))
            return out
        for l,E in enumerate(M):
            if i==l:continue
            T=E*Q(-1,n+1)
            terms=[]
            for _ in range(cap-1):
                terms.append(T)
                T=(W*T)*Q(-1,n+1)
            for a in range(size):
                for b in range(size):
                    h=[e[a,b]for e in terms]
                    if any(h):out[a].append((l,b,Rat([0]+h,prec=cap)))
        return out
    @lru_cache(None)
    def rec(mode,i,n,k):
        if n==-1:return {(i,k,(0,0,0)):one}
        out=defaultdict(blank)
        for j,l,coef in matrix(mode,i,n)[k]:
            p=[0]*len(MM[mode]);p[i]=n+1;p[j]-=1
            for (m,deg,r),w in apart(mode,tuple(p)).items():
                if m==i and deg==n:
                    assert n>=0 and w==1 and not any(r)
                    continue
                for (h,b,v),z in rec(mode,m,deg,l).items():
                    out[h,b,shift(r,v)]+=z*coef*w
        return {key:t for key,t in out.items()if active(t)}
    stage=defaultdict(blank)
    for (c,k,(x,y,r,u,v,w)),pol in table.items():
        V=pol*(-1 if (x+w)%2 else 1)
        for (i,n,Y),weight in apart(0,(r,x,w,u)).items():
            for (h,l,T),coef in rec(0,i,n,k+(3 if arg>=0 else 0)).items():
                stage[c,d*h+l,shift(shift(Y,T),(y,v,0))]+=V*weight*coef
    ans=defaultdict(blank)
    for (c,k,t),V in stage.items():
        if not active(V):continue
        for (i,n,Y),weight in apart(1,t).items():
            for (h,l,T),coef in rec(1,i,n,k).items():
                assert not any(Y) and not any(T)
                ans[c,h,l]+=V*weight*coef*(-1 if t[1]%2 else 1)
    return {key:v for key,v in ans.items()if active(v)}

def build(cap=7):
    from time import perf_counter
    start=perf_counter()
    T=compile_rows(cap)
    data=[]
    for arg,tab in T.items():
        A=reduce_one(arg,tab,cap)
        print(arg,len(tab),len(A),sum(bool(v[0])for v in A.values()),perf_counter()-start,flush=True)
        for ((idx,c),j,l),v in sorted(A.items()):
            data.append([idx,c,arg,j,l,list(map(str,v.coeffs()))])
    (results/'v20jetone_rows.json').write_text(json.dumps(dict(cap=cap,rows=data),separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':build()
