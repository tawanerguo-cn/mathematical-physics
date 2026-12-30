"""Exact decomposition of unregulated linear forms and streamlined path search."""
from v20jfull_groups import *
def poss(D,p):
    return [v for v in search0(D,choosevars(p))if not v[0]and (not v[2]or v[4][-1]==2)]
def pfrac(D,E,i,j):
    """Split g=f+w in the two sectors f^0 or g^0. Each split is an algebraic identity."""
    K=Set(D)
    a,b=K.keys[i],K.keys[j]
    assert not D[a][0,0] and not D[b][0,0]
    w=pp(b)-pp(a);s,d=K.product([(w,-1)])
    assert not d[i]and not d[j]and not any(m for m,k in zip(d,K.keys)if not D[k][0,0]and len(k)>1)
    T=defaultdict(Poly)
    for h,q in E.items():
        stack=[(h,q)]
        while stack:
            h,q=stack.pop()
            if h[i]>=0 or h[j]>=0:
                T[h]+=q
            else:
                for t,sig in [(j,s),(i,-s)]:
                    g=list(plus(h,d));g[t]+=1
                    stack.append((tuple(g),q*sig))
    return {a:b for a,b in T.items()if b}
def parts(D,E,p,depth=0):
    D,E=clean(D,E)
    V=poss(D,p)
    if V and V[0][3]<=190:
        return [(D,E,V[0][-2])]
    K=Set(D)
    ii=[i for i,a in enumerate(K.keys)if not D[a][0,0]and len(a)>1]
    support=lambda u:frozenset(i for i in ii if u[i]<0)
    if len(ii)>=2:
        for i,j in sorted(((i,j)for i,j in permutations(ii,2)if i<j),key=lambda u:-len(K.keys[u[1]])):
            if not any(u[i]<0 and u[j]<0 for u in E):continue
            try:T=pfrac(D,E,i,j)
            except (KeyError,AssertionError,ValueError):continue
            return parts(D,T,p,depth+1)
        subsets={support(u) for u in E}
        maximal=sorted([s for s in subsets if not any(s<t for t in subsets)],key=lambda s:sorted(s))
        if len(maximal)>1:
            groups=[{}for _ in maximal]
            for h,t in E.items():
                m=next(i for i,s in enumerate(maximal)if support(h)<=s)
                groups[m][h]=t
            return [a for T in groups for a in parts(D,T,p,depth+1)]
    if V:return [(D,E,V[0][-2])]
    raise NotImplementedError(('no order',p,len(E),[str(pp(k))for k in K.keys if len(k)>1]))
def treeparts(k,c,U=None):
    I,p,J=k
    if U is None:U=cases(c)[k]
    if p in ((0,2),(1,3)):
        D,E=angular(*k,U)
        return 'unscaled',parts(D,E,p)
    cls=FractionChart if 4 in p else Star
    assert getattr(cls,'single',False) or len(sectors(p))==1
    R=cls(*k);D,E=R.lean(R.expression(c,U))
    E={h:Poly(q.coeffs())for h,q in E.items()}
    return cls.__name__,parts(D,E,p)
def total(lst):
    r=defaultdict(int)
    for z in lst:
        for i,a in z.items():r[i]+=sy.sympify(a)
    return {k:str(sy.expand(t))for k,t in r.items()if sy.expand(t)}
def twos(show=False,path=signed):
    ctx.cap=15
    st=time.time()
    db=tab();out=json.loads(base.read_text())
    saved=json.loads(path.read_text())if path.exists()else {}
    out.update(saved)
    failures=[]
    seen={}
    for key,item in out.items():
        c,I,p,J=ast.literal_eval(key)
        a,v,f=signature((I,p,J),db[c,(I,p,J)])
        seen[a]=(key,v,f)
    for (c,k),items in sorted(db.items(),key=lambda u:(len(u[0][1][1]),u[0])):
        I,p,J=k
        key=key0(c,k)
        if key in out or len(p)!=2:continue
        a,v,f=signature(k,items)
        if a in seen:
            name,s,perm=seen[a]
            method='orbit';order=None
            w=sy.Rational(str(v/s))
            result={h:str(sy.expand(sy.sympify(x)*w))for h,x in out[name]['b'].items()}
            meta=dict(orbit=name,ratio=str(v/s),permutation=[perm[f[i]]for i in range(4)])
        else:
            try:
                method,units=treeparts(k,c)
                order=[od for D,E,od in units]
                if show:print(key,method,order,flush=True)
                result=total(push(D,E,od,show,compact=False)for D,E,od in units)
                meta={'parts':len(units)}
            except Exception as e:
                print('failed',key,type(e).__name__,str(e)[:180],flush=True)
                failures.append([key,type(e).__name__,str(e)[:1000]])
                continue
        row=dict(I=I,edges=p,J=J,count=len(items),id=items[0][-1],method=method,
                 order=order,b=result,**meta)
        saved[key]=out[key]=row
        seen[a]=(key,v,f)
        print('done',key,method,len(out),sum(t['count']for t in out.values()),round(time.time()-st,1),flush=True)
        path.write_text(json.dumps(saved,indent=1)+'\n',encoding='utf8')
        gc.collect()
    (results/'v20jfull_unfinished2.json').write_text(json.dumps(failures,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':twos()
