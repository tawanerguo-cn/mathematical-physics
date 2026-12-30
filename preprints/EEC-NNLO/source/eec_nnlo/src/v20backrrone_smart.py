"""Changes of the common energy or Schwinger reference, preserving both logarithmic volumes."""
from v20rfseven_guard import install
if __name__=='__main__':install(856)
from v20backrrone_geo import *

def changed(h,A,ids,M,order):
    X=ring().gens()[:4];V=X+((1+X[1],)if any(v[4]for v in M)else ())
    pairs=combinationsS(h,M)
    D={}
    shift=addv(addv(M[0],M[1]),addv(times(pairs[0][1],2),times(pairs[1][1],-3)))
    tilt=[]
    for j,x in enumerate(V):
        add(D,x,eye(1),shift[j])
        if M[0][j]or M[1][j]:tilt.append((fkey(x),M[0][j],M[1][j]))
    for j in (0,1,*(k+2 for k in ids)):add(D,pairs[j][0],eye(1),2 if j==0 else -3 if j==1 else 0)
    K=Set(D)
    piv=[K.lookup[fkey(x)]for x in V]
    T=defaultdict(lambda:defaultdict(P))
    for (c,u,v,w),p in A.items():
        ps=(-u,-v,*[-i for i in w])
        co,z=K.product([(x,j)for (x,b),j in zip(pairs,ps)])
        assert co==1
        s=(0,)*5
        for (x,m),j in zip(pairs,ps):s=addv(s,times(m,j))
        for m,q in p.terms():
            idx=list(z)
            e=tuple(int(i)+int(j<2)for j,i in enumerate(m[:-1]))
            for j,(k,col)in enumerate(zip(piv,zip(*M))):
                idx[k]+=sum(t*r for t,r in zip(e,col))+s[j]-int(j<4)
            T[c][tuple(idx)][int(m[-1])]+=q
    return D,T,order,tilt

def grouped(h,f,A,g,verbose,plans=None):
    sup=lambda w:tuple(i for i in (2,4,5,6)if w[i])
    union=set(sup(w)for c,u,v,w in A)
    used={}
    req=sorted(union,key=len,reverse=True)
    while req:
        target=req.pop(0)
        match=possible(h,target)if plans is None else plans(h,target)
        if not match:raise NotImplementedError((h.fs,target))
        best=(match[0][0],tuple(target),match[0])
        for piece in req.copy():
            b=tuple(sorted(set(best[1])|set(piece)))
            p=possible(h,b)if plans is None else plans(h,b)
            if p:
                best=p[0][0],b,p[0];req.remove(piece)
        ids=best[1]
        bucket={k:p for k,p in A.items()if set(sup(k[3]))<=set(ids)and k not in used}
        used.update(bucket)
        if not bucket:continue
        score,plan,order=best[2]
        M=tangent(plan)
        def go(h,A,I):return changed(h,A,I,M,order)
        print('mapping',ids,plan,order,flush=True)
        yield stage_eval(h,f,bucket,g,verbose,chart=go)
    assert set(used)==set(A)

def compute(k,name,fs,rows,plans=None):
    out=results/f'v20backrrone_d4_{k}_{name}.json'
    if out.exists():return
    print(k,name,flush=True)
    h,f,A,g=shape(fs,rows)
    values=list(grouped(h,f,A,g,True,plans=plans))
    ans={c:{str(j):str(sy.expand(sum(sy.sympify(t[c][str(j)])for t in values)))for j in range(-4,1)}
            for c in colors}
    out.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print('ready',k,name,[t['-4']for t in ans.values()],flush=True)
    return ans

if __name__=='__main__':
    for k in (3,2):
        names=set(sys.argv[1:])
        for name,fs,rows in inputs(k):
            if name in names:compute(k,name,fs,rows)
