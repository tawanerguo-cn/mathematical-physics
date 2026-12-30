"""Evaluate the enlarged i1 t system using rational vectors grouped by Euler periods."""
from v20jric_r import *
from v20rvjet_period import sym
def column(d):return defaultdict(lambda:Mat(d,1))
@lru_cache(None)
def partsym(v):
    return tuple((w,Q(str(q))) for q,w in (v.as_coeff_Mul()for v in s.Add.make_args(s.expand(v)))if q)
def vecaddsym(dst,p,v):
    for m,q in partsym(p):
        if q==1:dst[m]+=v
        elif q==-1:dst[m]-=v
        else:dst[m]+=v*q
def dpseudo(M):
    a=M.minpoly();z=Poly([0,1]);i=next(j for j,x in enumerate(a.coeffs())if x)
    g=Poly(a.coeffs()[i:])
    if g.degree()==0:return ()
    v,h,k=(z**(i+1)).xgcd(g)
    assert v==Poly([1])
    return tuple(((z**i*h)%a).coeffs())
def solve(M,P,x):
    y=Mat(x.nrows(),1)
    for a in reversed(P):y=M*y+x*a
    if M*y!=x:
        z=M*y-x
        raise ArithmeticError('endpoint projection',[(i,v)for i,[v]in enumerate(z.tolist())if v][:12])
    return y
def recombine(D,d):
    out=[[]for _ in range(d)]
    for m,v in D.items():
        for i,[x]in enumerate(v.tolist()):
            if x:out[i].append(s.Rational(str(x))*m)
    return [s.Add(*a)for a in out]
def endH(j,n,check=True,newdata=None):
    t=time.time()
    if newdata is None:
        A,V=boundary_seed(j,True)
        U,Y,Z,F=lifted(j);stride=1
    else:
        A,V,Z,F,stride=newdata
    d=F[0].rows;assert d==2*A[0].rows
    left=[i for i in range(d)if (i//stride)%2==0]
    right=[i+stride for i in left]
    assert all(X.extract(left,left)==a and X.extract(left,right).is_zero_matrix for X,a in zip(F,A))
    M=tuple(map(mat,F))
    print('residues',d,round(time.time()-t,1),flush=True)
    seeds=[]
    for v in V[:n+1]:
        # H-1 vanishes uniformly as r=O(t). Its t=0 branches are all subleading.
        W=s.Matrix([w for x in v for w in (x,s.S.Zero)])if newdata is None else v
        seeds.append(split(W))
    Zm=tuple(map(mat,Z))
    for vi in seeds:
        for z in vi.values():
            k=Z[0].rows
            assert not sum((q*Mat(z.tolist()[h*k:(h+1)*k])for h,q in enumerate(Zm)),Mat(k,1))
    PL,PR=map(dpseudo,M[:2])
    print('inverse',len(PL),len(PR),round(time.time()-t,1),flush=True)
    if check:old=kernel6(j)
    result=[]
    for h in range(n+1):
        seed=seeds[h]
        reg0=[column(d)for _ in range(3)]
        for k in range(h):
            for c,x in seeds[h-k-1].items():
                def push(w,y):
                    if len(w)==k:
                        for i in range(3):
                            p=letter((i,)+w)
                            if p:vecaddsym(reg0[i],c*p,y)
                        return
                    for i,L in enumerate(M):
                        z=L*y
                        if z:push((i,)+w,z)
                push((),x)
        endpoint=column(d)
        for c,x in seed.items():endpoint[c]+=x
        for i in range(3):
            for c,x in reg0[i].items():endpoint[c]+=M[i]*x
        for c,x in seed.items():
            if x:reg0[0][c]+=solve(M[0],PL,x)
        for c,x in endpoint.items():
            if x:reg0[1][c]-=solve(M[1],PR,x)
        for c in set.union(*(set(D)for D in reg0)):
            assert not sum((A0*D[c]for A0,D in zip(M,reg0)),Mat(d,1))
        v=sum((recombine(D,d)for D in reg0),[])
        if check:assert all(not s.expand(x-y)for x,y in zip((x for i,x in enumerate(v)if i//stride%2==0),old[h])),(j,h)
        result.append(v)
        print('level',h,'terms',len(endpoint),round(time.time()-t,1),flush=True)
    return result

def saveH(j,n):
    path=results/f'v20jric_rpole_K{j}.json'
    if path.exists():
        data=json.loads(path.read_text(encoding='utf8'))
        if n<len(data):return tuple(tuple(map(s.sympify,row))for row in data)
    data=endH(j,n)
    path.write_text(json.dumps([list(map(str,row))for row in data],separators=(',',':'))+'\n',encoding='utf8')
    return data
def calculate():
    res=[[]for _ in range(8)]
    for j in sorted(set(k[0]for k,H in rawsource())):
        obj=json.loads(pathH(j).read_text(encoding='utf8'))
        assert 1<=obj['valuation']<=8
        n=7-obj['valuation']
        K=saveH(j,n)if obj['active']else kernel6(j)
        for i,g,V in obj['rows']:
            A=reg(tuple(g))
            for k,w in enumerate(V):
                v=s.Rational(w)
                if not v:continue
                for q in range(8-k):res[k+q].append(v*sum(A[u]*K[q-u][i]for u in range(q+1)))
    ans={k-6:s.expand(s.Add(*v))for k,v in enumerate(res)}
    assert not any(v.free_symbols for v in ans.values())
    (results/'v20jric_rpole_cut1.json').write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf8')
    print(ans)
if __name__=='__main__':calculate()
