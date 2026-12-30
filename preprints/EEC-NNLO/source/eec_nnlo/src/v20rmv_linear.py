"""Sufficient tests of linear reducibility using exact rational factorization."""
from v20rmv import *
from flint import fmpq_mpoly_ctx as Ctx
names='ftPabcde'
B=Ctx.get(tuple(names));f,t,P,*a=B.gens();one=B.constant(1)
cache={}
@lru_cache(64000)
def factors_h(s):
    p=cache[s]
    if p.is_constant():return ()
    if p.total_degree()==1:return (s,)
    return tuple(key(q)for q,n in p.factor()[1])
def key(p):
    assert p
    s=str(p/p.leading_coefficient())
    if s not in cache:cache[s]=p/p.leading_coefficient()
    return s
def factors(p):return factors_h(key(p))if p else ()
def fact_all(polys):
    return tuple(sorted({q for p in polys for q in factors(p)}))
def mass(E):
    r=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    vals=[0*P,P*f*t,P*f*(1-t),P*(1-f)*t,P*(1-f)*(1-t),1-P]
    return sum((s for (i,j),s in zip(r,vals)if E>>i&1 and E>>j&1),0*P)
def k0(E,N,I,piv):
    L=I or tuple(range(len(N)))
    Y=iter([*a])
    x={j:one if j==piv else next(Y) for j in L}
    H=sum(x.values())
    def e(i,j):return mass(N[i]^N[j])
    row=[f,1-f,P,1-P,t,1-t,H,*x.values()]+[mass(m)for m in set(E)if m!=3]
    if I:
        assert len(L) in (2,3)
        assert (N[L[0]]^N[L[-1]])==3
        row+=[sum((x[i]*e(i,j)for i in L),0*P)for j in range(len(N))if j not in L]
    else:row.append(sum((x[i]*x[j]*e(i,j)for i,j in combinations(L,2)),0*P))
    return fact_all(row)
@lru_cache(80000)
def parts(s,j):
    name=names[j];p=cache[s]
    m=p.degrees()[j]
    if not m:return p,None
    if m>1:return None,None
    return p.subs({name:0}),p.derivative(j)
@lru_cache(50000)
def step(F,j,limit=34):
    carry=set();leaves=[]
    for s in F:
        d,a=parts(s,j)
        if d is None:return None
        if a is None:carry.add(s)
        else:
            carry.update(factors(a))
            carry.update(factors(d))
            if j<=2:carry.update(factors(a+d))
            for c,b in leaves:carry.update(factors(d*b-c*a))
            leaves.append((d,a))
        if len(carry)>limit:return None
    return tuple(sorted(carry))
@lru_cache(50000)
def solve(F):
    if not F:return ''
    rank=[]
    for j in range(len(names)):
        degs=[cache[s].degrees()[j]for s in F]
        if max(degs)==1:rank.append((sum(degs)+(8 if j<3 else 0),j))
    for _,j in sorted(rank):
        G=step(F,j)
        if G is not None:
            o=solve(G)
            if o is not None:return names[j]+o
    return None
def k0_check():
    D=defaultdict(list)
    for g,i,k,j,E,N,I,*args in lanes():
        if k:continue
        D[N,I,tuple(sorted(set(E)&{13,14}))].append([g,i])
    solved=Counter();rows=[]
    for (N,I,E),ids in D.items():
        opt=I or tuple(range(len(N)))
        for p in opt:
            F=k0(E,N,I,p)
            order=solve(F)
            if order is not None:break
        solved[bool(I),bool(order)]+=len(ids)
        rows.append(dict(N=N,I=I,E=E,pivot=p,order=order,polys=F,ids=ids))
    print('k0',solved,len(D),'keys',len(cache),flush=True)
    return rows
if __name__=='__main__':
    rows=k0_check()
    print([(r['N'],r['E']) for r in rows if not r['order']][:50])
    (results/'v20rmv_linear.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
