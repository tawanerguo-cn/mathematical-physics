"""Initial k=1 reduction by a Schwinger transform of the transverse plane."""
from v20rmv import *
from flint import fmpq_mpoly_ctx as Ctx
from itertools import product
names='abcdefghi'
C=Ctx.get(tuple(names));a=C.gens();one=C.constant(1)
# Keep the transverse polynomial ring separate from v20rmv_linear.
cache={}
def key(p):
    assert p
    x=p/p.leading_coefficient()
    s=str(x)
    cache.setdefault(s,x)
    return s
@lru_cache(64000)
def factors_h(s):
    p=cache[s]
    if p.is_constant():return ()
    if p.total_degree()==1:return (s,)
    return tuple(key(q)for q,n in p.factor()[1])
def factors(p):return factors_h(key(p))if p else ()
def fact_all(polys):
    return tuple(sorted({q for p in polys for q in factors(p)}))
@lru_cache(80000)
def parts(s,j):
    p=cache[s]
    m=p.degrees()[j]
    if not m:return p,None
    if m>1:return None,None
    return p.subs({names[j]:0}),p.derivative(j)
@lru_cache(100000)
def step(F,j,limit=28):
    carry=set();leaves=[]
    for s in F:
        d,b=parts(s,j)
        if d is None:return None
        if b is None:carry.add(s)
        else:
            carry.update(factors(b))
            carry.update(factors(d))
            for c,e in leaves:carry.update(factors(d*e-c*b))
            leaves.append((d,b))
        if len(carry)>limit:return None
    return tuple(sorted(carry))
@lru_cache(100000)
def solve(F):
    if not F:return ''
    rank=[]
    for j in range(len(names)):
        degs=[cache[s].degrees()[j]for s in F]
        if max(degs)==1:rank.append((sum(degs)+(5 if j<2 else 0),j))
    for _,j in sorted(rank):
        G=step(F,j)
        if G is not None:
            o=solve(G)
            if o is not None:return names[j]+o
    return None
def setup(E,N,I,fix=2,pivot=(),choose=0):
    # Positive energy chart, set one hard energy to one.
    src=iter(a)
    e=[one if i==fix else next(src)for i in range(3)]
    x,y,r=e
    mass=lambda q:sum((e[j]for j in range(3)if q>>j&1),0*one)
    row=[x,y,r,x+y+r]+[mass(m)for m in E if m&8]
    form=[0*one]*3
    if I:
        alpha={j:one if j in pivot else next(src)for j in I}
        row.extend(alpha.values());row.append(sum(alpha.values()))
        for j in range(len(N)):
            if j not in I:row.append(sum(mass(N[i]^N[j])*alpha[i]for i in I))
        for i,j in combinations(I,2):
            for t,m in enumerate((3,5,6)):
                if (N[i]^N[j])&m==m:form[t]+=alpha[i]*alpha[j]
    else:
        U=tuple(i for i,m in enumerate(N)if m<8)
        V=tuple(i for i,m in enumerate(N)if m>=8)
        alpha={j:one if j in pivot else next(src)for j in U+V}
        row.extend(alpha.values());row+=[sum(alpha[j]for j in k)for k in (U,V)]
        row.append(sum(mass(N[i]^N[j])*alpha[i]*alpha[j]for i in U for j in V))
    opts=[j for j in (5,6,7)if j in E]
    if any(form):opts.append(0)
    if not opts:return ()
    fixed=opts[choose]
    z={i:one if i==fixed else next(src)for i in opts}
    row.extend(z.values())
    P,Q,F=form
    U=z.get(5,0)+z.get(7,0)+z.get(0,0)*Q
    V=z.get(6,0)+z.get(7,0)+z.get(0,0)*F
    G=z.get(7,0)+z.get(0,0)*P
    A=x*U+y*V;B=r*U*V+G*A
    if not A or not B:return ()
    row+=[A,B]
    return fact_all(row)
def pivots(N,I):
    if I:return [(i,)for i in I]
    return list(product([i for i,m in enumerate(N)if m<8],[i for i,m in enumerate(N)if m>=8]))
def check(level=0):
    rows=[];count=Counter()
    D=defaultdict(list)
    for g,i,k,j,E,N,I,*args in lanes():
        if k:D[tuple(sorted(set(E)&{5,6,7,11,13,14})),N,I].append([g,i])
    for (E,N,I),ids in sorted(D.items(),key=lambda item:(len(item[0][-1]),len(item[0][1]))):
        if level>=0 and len(I)!=level:continue
        num=0;done=False
        for fix in (2,0,1):
            for pivot in pivots(N,I):
                for ch in range(len(set(E)&{5,6,7})+int(bool(I))):
                    F=setup(E,N,I,fix,pivot,ch)
                    order=solve(F)
                    num+=1
                    if order is not None:done=True;break
                if done:break
            if done:break
        count[len(I),int(done)]+=len(ids)
        rows.append(dict(E=E,N=N,I=I,pivot=pivot,fix=fix,choose=ch,order=order,polys=F,ids=ids))
        if len(rows)%30==0:print(len(rows),count,len(cache),flush=True)
    print('done',len(rows),count,len(cache),flush=True)
    return rows
if __name__=='__main__':
    import sys
    level=int(sys.argv[1])
    rows=check(level)
    (results/f'v20rmv_k1_{level}.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
