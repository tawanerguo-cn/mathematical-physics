"""Check untransformed Schwinger slopes before any numerator cancellations."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin_data import source,owned
from v20jfull import chart,Set,results,json
from v20rayaudit import audit
from v20rfour import group_rows
from collections import Counter


def supports(N):
    original={}
    for (I,p,J),U in source(N):
        original[I,p,J]={(c,b,tuple(x),tuple(d),n,q)for c,b,x,d,n,q in U}
    regulated={};stats=Counter()
    for I,J,U in group_rows(N,True):
        if I not in ((15,),(15,15)):continue
        for c,b,x,d,n,q,r in U:
            p=tuple(i for i,v in enumerate(d)if v<0)
            if not owned(I,p):continue
            stats[r]+=1
            key=I,p,J
            regulated.setdefault(key,set())
            if not r:regulated[key].add((c,b,tuple(x),tuple(d),n,q))
    assert set(original)<=set(regulated)
    for k,V in regulated.items():assert V==original.get(k,set()),k
    return sorted({(p,J)for _,p,J in regulated}),stats


def verify(N=1):
    cases,stats=supports(N)
    rows=[];bad=[]
    for p,J in cases:
        D=chart(p,J)
        order=[0,1,2,*[7+i for i in p]]
        rays=audit(D,{Set(D).one[1]:1},order,False)
        unshifted=[v for v,a,m in rays if not a]
        for v in unshifted:
            if any(v[:3]) or min(v[3:],default=0)<0:bad.append([p,J,v])
        rows.append(dict(p=p,J=J,rays=len(rays),unshifted=unshifted))
    out=dict(scope='Before angular derivatives and energy simplification. Gauge x3=1.',
             N=N,groups=len(cases),by_regulator_power=stats,rows=rows,
             rays=sum(v['rays']for v in rows),zero=sum(len(v['unshifted'])for v in rows),
             exceptions=bad)
    print(out['groups'],out['rays'],out['zero'],stats,len(bad),bad[:8],flush=True)
    assert not bad
    (results/f'v20rffin_fan_{N}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out


if __name__=='__main__':verify()
