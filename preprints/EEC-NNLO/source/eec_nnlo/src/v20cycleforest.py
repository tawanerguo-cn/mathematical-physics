"""Forest remnants of the angular Gram reduction in v20cyclecut."""
from v20cyclecut import keys,reduce_case
from v20last import *
from v20rayaudit import audit
def record(k,c,L,show=False):
    I,p,J=k
    mode=FractionChart if 4 in p else Star
    R=mode(*k)
    D,E=R.lean(R.expression(c,L))
    natural=R.paths(D)
    V=natural or search0(D,R.vars)
    if not V:raise NotImplementedError((k,'path'))
    order=V[0][1 if natural else 5]
    if not natural:assert V[0][0]==0
    rays=audit(D,E,order,False)
    bad=[q for q in rays if not q[1]and q[2]<=0]
    if bad:raise NotImplementedError((k,bad))
    if natural:
        d=len(order);N=d+2
        T=action(D,vectors(E,N),order,mzv(N),N,show)
    else:
        l,C,Z,h,m=prepare(k,order,show,mode,c,L)
        T=close(l,C,Z,h,m,show)
    Y=normalise(T,len(order))
    return dict(I=I,p=p,J=J,terms=len(L),order=order,chart=mode.__name__,
        rays=len(rays),b={str(i):str(z)for i,z in Y.items()if z})
def target(k,L):
    I,p,J=k
    return 15 in I and len(p)<=2
def solve(k0,c,show=False):
    ctx.cap=14
    H=keys[k0]
    init=cases(c)[H]
    if not init:return
    path=results/f'v20cyclecut_{init[0][-1]}_{c}.json'
    V=reduce_case(H,c)
    order=sorted((k for k,v in V.items()if target(k,v)),key=lambda k:(len(k[1]),len(V[k]),k))
    rows=json.loads(path.read_text(encoding='utf8'))['rows']if path.exists()else []
    seen={(tuple(t['I']),tuple(t['p']),tuple(t['J']))for t in rows}
    for k in order:
        if k in seen:continue
        now=time.monotonic()
        try:row=record(k,c,V[k],show)
        except (AssertionError,NotImplementedError)as exc:
            print('pending',k,type(exc).__name__,str(exc)[:200],flush=True)
            continue
        rows.append(row);seen.add(k)
        print('ok',c,k,round(time.monotonic()-now,2),flush=True)
        out=dict(source=H,color=c,records=len(init),rows=rows,forest_complete=seen==set(order),
                 scheme='b=-epsilon. Divide by (1-b) after adding the other two branches.')
        path.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
        gc.collect()
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        i,c=map(int,arg.split('-'))
        solve(i,c)
