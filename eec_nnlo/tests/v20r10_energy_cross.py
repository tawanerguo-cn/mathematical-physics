"""Second energy chart, collecting rational functions before reducing moments."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_table import *
from flint import fmpq_mpoly_ctx as Ctx
X=Ctx.get(tuple('udvefgb'))
u,d,v,e,f,g,b=X.gens()

def collapse(group,mass,plain):
    pieces=defaultdict(dict)
    for ((p,x,y,r,C,A),k,(c,n)),q in group.items():
        if not q.length():continue
        G=p-y-r-1
        # r=1-u, y=uv, x=u(1-v). Moving factors 1-uv, 1-u+uv.
        t=(x+y+A+1,r,y,x,C,G)
        pieces[c,n,k,min(C,0),min(G,0)][t]=q
    while pieces:
        (c,n,k,_,_),dic=pieces.popitem()
        base=tuple(min(column)for column in zip(*dic))
        mono={}
        for p,q in dic.items():
            shift=tuple(i-j for i,j in zip(p,base))
            for j,w in enumerate(q.coeffs()[:cap]):
                if w:mono[shift+(j,)]=w
        T=X.from_dict(mono).compose(u,1-u,v,1-v,1-u*v,1-u+u*v,b)
        D=defaultdict(lambda:[Q(0)]*cap)
        for (i,_,j,_,_,_,t),w in T.terms():
            D[int(i),int(j)][int(t)]=w
        for (i,j),z in D.items():
            p,r,y,x,C,G=base
            y+=j
            A=p+i-y-x-1
            yield (c,n,mass,k+2*plain,(x,y,r,A,C,G)),Series(z,prec=cap)

def check(order):
    local()
    start=time.perf_counter()
    pool=rows(order)
    info={}
    total=defaultdict(lambda:sy.S.Zero)
    while pool:
        m,l=min(pool,key=lambda t:len(pool[t]))
        group=pool.pop((m,l))
        path0=destrows(order,f'cross_{m}_{l}')
        if not path0.exists():
            W={}
            for key,q in collapse(group,m,l):
                if key in W:W[key]+=q
                else:W[key]=q
            print('compressed',m,l,len(group),len(W),int(usage()[1]),round(time.perf_counter()-start,1),flush=True)
            D=S.totals(W,save=False,cross=True)
            write(path0,dict(input=len(group),kept=len(W),coefficients=[[*k,str(v)]for k,v in D.items()]))
            parts.cache_clear()
            del W
        block=read(path0)
        info[f'{m}_{l}']=(block['input'],block['kept'])
        for c,n,j,w in block['coefficients']:total[colors[c],n,j]+=sy.sympify(w)
    total={k:q for k,w in total.items()if (q:=sy.expand(w))}
    ref=results/f'v20r10_n{order}_poles.json'
    other={(c,n,j):sy.sympify(q)for c,n,h,j,q in read(ref)['terms']}
    assert total==other,[(k,total.get(k),other.get(k))for k in sorted(total.keys()|other.keys())if total.get(k)!=other.get(k)]
    write(results/f'v20r10_n{order}_energy_check.json',
          dict(scope='Second energy chart and independent endpoint moments on the same transverse input.',
               chart='r=1-u,y=uv',reference=ref.name,through_b=-2,order=order,groups=info,
               matches=len(total),terms=[[*k,str(v)]for k,v in sorted(total.items())]))
    print('matched',order,len(total),round(time.perf_counter()-start,1),flush=True)

if __name__=='__main__':check(int(sys.argv[1]))
