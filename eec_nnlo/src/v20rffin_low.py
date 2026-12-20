"""Single-column, checkpointed remainder for the full-mass triangles."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin_hybrid import *
from v20rffin_guard import usage
from v20rffin_data import source,orbit


def save(path,data):
    temp=path.with_suffix('.new')
    temp.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
    temp.replace(path)


def basis0(U,cnt):
    names=sorted(cnt)
    A=defaultdict(lambda:[Q(0)]*len(names))
    for c,b,x,d,v in U:A[b,x,d][names.index(c)]+=v
    T,r=Mat(list(A.values())).rref()
    cols=[names[i]for i in pivot(T,r)]
    rel={str(c):{str(t):str(T[j,i])for j,t in enumerate(cols)if T[j,i]}for i,c in enumerate(names)}
    return cols,rel


def solve_one(k,c,U,memo,target,show=False,route=None):
    import v20rffin as core
    core.stride=max(core.stride,ctx.cap+1+max((row[1]for row in U),default=0))
    label=str((k,c))
    entry=memo.setdefault(label,dict(parts=[]))
    if entry.get('complete'):return entry
    method,V=hybrid_plan(k,[w for w in U if w[0]==c],[c])
    entry.update(method=method)
    for i,(D,E,order)in enumerate(V):
        if i<len(entry['parts']):continue
        if 10 in k[2] and method=='hybrid_ratio' and fkey(1+ring().gens()[8]) in D:
            allowed=[v[-2]for v in paths0([pp(f)for f in D],m=(0,1,3,7,8,9))
                     if not v[0]and(not v[1]or v[3][-1]==2)]
            pref=(8,3,7,9,0,1) if route is None else route
            if pref in allowed:order=pref
        rays=audit(D,E,list(order),False)
        assert all(a or b>0 for v,a,b in rays)
        print('start',label,i,len(E),order,usage(),flush=True)
        tic=time.monotonic()
        v=pushall(D,E,order,[c],show)
        part=dict(order=order,size=len(E),rays=len(rays),b=v)
        entry['parts'].append(part)
        save(target,memo)
        gc.collect()
        print('done',label,i,round(time.monotonic()-tic,2),usage(),flush=True)
    entry['complete']=True
    save(target,memo)
    return entry


def run_low(N=1,show=False,just=None,one=None,route=None):
    target=results/f'v20rffin_low_{N}.json'
    path=results/f'v20rffin_hybrid_{N}.json'
    memo=json.loads(target.read_text(encoding='utf8'))if target.exists()else {}
    data=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    keys=sorted({min(orbit(k))[0]for k,U in source(N)if len(k[1])==3})
    for k in keys:
        if str(k)in data:continue
        if just is not None and just!=k[2]:continue
        U,cnt=db(N,only={k})[k]
        cols,rel=basis0(U,cnt)
        units=[]
        for c in sorted(cols,key=lambda j:cnt[j]):
            if one is not None and c!=one:continue
            obj=solve_one(k,c,U,memo,target,show,route)
            for row in obj['parts']:
                b={i:{j:str(sy.expand(sy.Rational(t[str(c)])*sy.sympify(a)))
                      for j,a in row['b'][str(c)].items()}for i,t in rel.items()if str(c)in t}
                units.append(dict(row,method=obj['method'],col=c,b=b))
        if one is not None and len(cols)>1:continue
        assert all(memo[str((k,c))]['complete']for c in cols)
        ans={str(c):total(r['b'].get(str(c),{})for r in units)for c in cnt}
        data[str(k)]=dict(I=k[0],p=k[1],J=k[2],method='hybrid_by_color',units=units,relations=rel,
                          counts=dict(cnt),b=ans)
        save(path,data)
        print('complete',k,len(data),flush=True)
        gc.collect()


if __name__=='__main__':
    import argparse
    d=argparse.ArgumentParser()
    d.add_argument('--show',action='store_true')
    d.add_argument('--J',nargs='*',type=int)
    d.add_argument('--one',type=int)
    d.add_argument('--N',type=int,default=1)
    d.add_argument('--route',nargs=6,type=int)
    z=d.parse_args()
    run_low(z.N,z.show,None if z.J is None else tuple(z.J),z.one,tuple(z.route)if z.route else None)
