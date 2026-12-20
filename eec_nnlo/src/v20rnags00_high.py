"""The double external pole in group 70. Collect the angular jet before projection."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_parent import *
from v20rnags00_tiles import clean,addcols,compact2
from v20rmv_pinch import G
def check_parent():
    N,E=list(groups())[70];T=cached(N,E,70)
    report0=[]
    for c,k,bound in ((4,0,10),(2,0,65)):
        items=[(t,v)for t,v in T.items()if t[0]==c and t[1][0]==(-2 if c==2 else -1)]
        rows=dict(items[:bound])
        A=parent_fast(N,rows,k)
        B=parent(N,rows,k)
        assert set(A)==set(B)
        for h in A:
            m,w=B[h]
            lo,p=normalize([A[h],(m,-w)])
            if p:
                Z=list(G);x,y,m,t=Z[:4]
                Z[5]=x+y;Z[2]=1-x-y;Z[4]=1-t
                assert not p.compose(*Z),(c,h,lo)
            report0.append([c,k,len(rows),h,len(A[h][1]),len(B[h][1])])
    atomic(results/'v20rnags00_parent_check.json',dict(columns=['color','n','sample','a','first_external','first_loop'],equal=report0))
    report('parent comparison',len(report0))
def chunks(V,limit=170000):
    if len(V)<=limit:
        yield V
        return
    q={}
    # V.terms() materializes both the full exponent table and coefficient table.
    for idx in range(len(V)):
        q[tuple(map(int,V.monomial(idx)))]=V.coefficient(idx)
        if len(q)>=limit:
            W=Qctx.from_dict(q)
            q.clear()
            yield W
    if q:yield Qctx.from_dict(q)
def aggregate():
    group=70;c=2;n=0
    N,E=list(groups())[group];plan=beta_plan(c,n)
    tag=beta_tag(c,n)+'_ext'
    meta=work/(tag+'_ledger.json')
    if not meta.exists():
        T=cached(N,E,group)
        raw={k:v for k,v in T.items()if k[0]==c}
        del T
        report('raw high',len(raw))
        Y=parent_fast(N,raw,n)
        del raw
        clean()
        records={}
        for a in sorted(Y,reverse=True):
            name=work/(tag+f'_a{a}.gz')
            info=name.with_suffix('.json')
            lo,V=Y.pop(a)
            if info.exists():
                stat=json.loads(info.read_text(encoding='utf8'))
                assert stat['terms']==len(V)
                records[a]=stat
                continue
            B={}
            for i,q in enumerate(chunks(V,62000)):
                D=connection(Pack(triangle,(),plan[2],7))
                unit=work/(tag+f'_a{a}_62k_{i}.gz')
                if unit.exists():
                    A=restore(unit)
                else:
                    _,A=packbeta({a:(lo,q)},plan[2],4)
                    A=compact2(A,D)
                    if A:store(unit,A)
                B=addcols(B,A)
                if i%4==3 or len(B)>120000:B=compact2(B,D)
                del A
                if projected.cache_info().currsize>1500:projected.cache_clear()
                report('projected',a,i,len(B))
            B=compact2(B,D)
            if B:store(name,B)
            stat=dict(terms=len(V),rows=len(B))
            atomic(info,stat);records[a]=stat
            del B,V
            clean()
        atomic(meta,records)
    records=json.loads(meta.read_text(encoding='utf8'))
    U=Pack(triangle,(),plan[2],7)
    D=connection(U)
    A={}
    for a,t in records.items():
        if not t['rows']:continue
        name=work/(tag+f'_a{a}.gz')
        vals=restore(name)
        assert len(vals)==t['rows']
        A=addcols(A,vals)
        del vals
    report('prepared',len(A),records)
    return D,A,plan,tag
def run_high(stop_after=None):
    name=beta_tag(2,0)
    if (work/(name+'.json')).exists():return
    D,A,plan,tag=aggregate()
    clean()
    q,prof=push(D,A,plan[-1],tag,'scalar',extra=1,stop_after=stop_after)
    if q is None:
        report('checkpoint',tag,prof)
        return
    atomic(work/(name+'.json'),dict(group=70,color=2,n=0,plan=plan,profile=prof,b=q))
    report('high complete',q)
if __name__=='__main__':
    import sys
    for mode in sys.argv[1:]:
        if mode=='check':check_parent()
        elif mode=='prepare':aggregate()
        elif mode=='first':run_high(stop_after=1)
        elif mode=='run':run_high()
        elif mode=='sum':beta_sum()
        else:raise ValueError(mode)

