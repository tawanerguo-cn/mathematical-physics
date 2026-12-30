"""Resumable evaluation by colour and z power, with one worker."""
from v20r00 import *
from v20r00_pack import prepare_fast
from v20r00_sum import merge
import os,psutil
from v20input import save_lines
from v20kernel import raw_loop
from pathlib import Path

def persist(path,d):
    t=path.with_suffix('.part')
    t.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    os.replace(t,path)

def relation(U,V):
    """Regular colour proportionality on every monomial, mod b^(K+1)."""
    if U.keys()!=V.keys():return
    def val(M):return next((i for i,q in enumerate(M.entries())if q),M.nrows())
    k=min(V,key=lambda t:val(V[t]))
    cap=V[k].nrows()
    d=val(V[k])
    if d==cap or val(U[k])<d:return
    q=Series(U[k].entries()[d:],prec=cap-d)/Series(V[k].entries()[d:],prec=cap-d)
    P=Poly(q.coeffs())
    if not P:return
    mod=Poly([0]*cap+[1])
    for k,v in V.items():
        if (P*Poly(v.entries()))%mod!=Poly(U[k].entries()):return
    return P

def one(i,limit=0,show=False,sparse=True,unit_limit=None):
    dest=results/f'v20r00_{i:02d}_{limit}.json'
    if dest.exists():return
    if limit<0 and (results/f'v20r00_{i:02d}_0.json').exists():return
    N,E=list(groups())[i]
    ids=[g for g,*_ in groups()[N,E]]
    t=time.monotonic()
    if limit<0:
        from v20kernel import routes
        if all(-routes('RV')[g][0].count(3)>limit for g in ids):
            persist(dest,dict(N=N,E=E,ids=ids,plan=None,limit=limit,terms=[],
                              reason='The explicit mass T3 power cannot reach the requested negative z order.'))
            print('zero by T3',i,len(ids),flush=True)
            return
    cfg=best(N,E)
    print('plan',i,cfg,flush=True)
    if cfg is None:return
    _,_,piv,path=cfg
    D,A=prepare_fast(N,E,piv,limit,None,False)
    print('prepared',i,[(t,len(v))for t,v in A.items()],round(time.monotonic()-t,2),flush=True)
    angular.cache_clear()
    raw_loop.cache_clear()
    gc.collect()
    p=results/f'v20r00_parts_{i:02d}_{limit}.json'
    out=json.loads(p.read_text(encoding='utf8'))if p.exists()else dict(N=N,E=E,groups=ids,plan=cfg,keys=sorted(A),through=limit,parts={})
    assert out['groups']==ids and [tuple(t)for t in out['keys']]==sorted(A)
    count=0
    for k,T in sorted(A.items(),key=lambda w:(w[0][1],len(w[1]))):
        c,n=k
        u=colors[c]+'_'+str(n)
        if u in out['parts']:continue
        if unit_limit and len(T)>unit_limit:continue
        if n<limit:
            old=results/f'v20r00_{i:02d}_{n}.json'
            if n<-1 and limit>=0 and (results/f'v20r00_{i:02d}_-1.json').exists():
                old=results/f'v20r00_{i:02d}_-1.json'
            if old.exists():
                rows=json.loads(old.read_text(encoding='utf8'))['terms']
                out['parts'][u]=[q for q in rows if q[:2]==[colors[c],n]]
                continue
        related=False
        for (col,h),U in A.items():
            ref=colors[col]+'_'+str(h)
            if h!=n or ref not in out['parts']:continue
            coeff=relation(T,U)
            if not coeff:continue
            val=defaultdict(int)
            for _,_,z,j,q in out['parts'][ref]:
                for t,a in enumerate(coeff.coeffs()):
                    if j+t<=0:val[z,j+t]+=s.Rational(str(a))*s.sympify(q)
            out['parts'][u]=[[colors[c],n,z,j,str(s.expand(q))]for (z,j),q in val.items()if s.expand(q)]
            out.setdefault('proportional',{})[u]=[ref,list(map(str,coeff.coeffs()))]
            persist(p,out)
            related=True
            break
        if related:continue
        print('start',i,u,len(T),flush=True)
        if sparse in ('native','fold'):
            if sparse=='fold':from v20r00_fast import push,cacheclear
            else:from v20rmv_hard import push,cacheclear
            values,profile=push(D,T,path,show,tag=f'{i}_{c}_{n}')if sparse=='fold'else push(D,T,path,show)
            out['parts'][u]=[[colors[c],n,0,int(j),w]for j,w in values.items()]
            cacheclear()
        else:out['parts'][u]=integrate(D,{k:T},path,show,False,sparse)
        persist(p,out)
        gc.collect()
        count+=1
        print('done',i,u,round(time.monotonic()-t,2),psutil.Process().memory_info().rss//1048576,flush=True)
    if len(out['parts'])!=len(A):return
    terms=sorted(t for q in out['parts'].values()for t in q)
    persist(dest,dict(N=N,E=E,plan=cfg,ids=ids,limit=limit,terms=terms))
    merge(limit)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('ids',nargs='*',type=int)
    p.add_argument('-n',type=int,default=0)
    p.add_argument('--show',action='store_true')
    p.add_argument('--plain',action='store_true')
    p.add_argument('--transfer',action='store_true')
    p.add_argument('--native',action='store_true')
    p.add_argument('--fold',action='store_true')
    p.add_argument('--cap',type=int)
    a=p.parse_args()
    if a.native or a.fold:
        from v20rfguard import guard
        guard(850)
    for i in a.ids or range(62):
        try:one(i,a.n,a.show,'fold'if a.fold else 'native'if a.native else 'transfer'if a.transfer else not a.plain,a.cap)
        except Exception:
            import traceback
            traceback.print_exc()
        gc.collect()
    merge(a.n)
