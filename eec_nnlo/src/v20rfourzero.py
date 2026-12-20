"""Hard-loop group 62 at z^0. Per-color checkpoints with bounded integer transport."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rmv_hard import *
from v20rfringnat import native
from flint import ctx
from hashlib import sha256
import v20kernel as ker
from unittest.mock import patch
root=results.parent/'build'/'v20rfourzero'
outpath=results/'v20rmv_00_62_0.json'
def save(path,d):
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    tmp.replace(path)
def load(path):
    return json.loads(path.read_text(encoding='utf8'))
def params():
    N,E=list(groups())[62]
    ids=[g for g,*_ in groups()[N,E]]
    return N,E,ids,best(N,E)
def sources(ids):
    need=defaultdict(set)
    for g in ids:
        for src,index,*_ in ker.routes('RV')[g][-1]:
            need[src].add(index)
    tables={}
    for src,idx in need.items():
        # Materialize only the indexed rows, one JSON value at a time.
        with gzip.open(results/ker.files[src],'rt',encoding='utf8')as file:text=file.read()
        start=text.index('"rows":[')+8
        dec=json.JSONDecoder();pos=start;kept={}
        k=0
        while True:
            x,pos=dec.raw_decode(text,pos)
            if k in idx:kept[k]=x
            assert text[pos] in ',]'
            if text[pos]==']':break
            pos+=1
            k+=1
        assert idx==set(kept)
        obj=json.loads(text[:start]+text[pos:])
        obj['rows']=kept;tables[src]=obj
        status('source',src,len(kept),sum(len(y[-1])for y in kept.values()))
        del text
    return tables
def getraw(only=None):
    root.mkdir(exist_ok=True,parents=True)
    N,E,ids,plan=params()
    status(62,N,E,ids,plan)
    f=root/'raw62.gz'
    if not f.exists():
        data=sources(ids)
        def streaming(self):
            for c in sorted(set(row[-1]for row in self.rows)):yield from self.loop_terms(c)
        with patch.object(ker,'raw_loop',data.__getitem__),patch.object(ker.Family,'terms',streaming):
            T=raw(N,E,0,None,True)
        del data
        ker.raw_loop.cache_clear();gc.collect()
        tmp=f.with_suffix('.part')
        save_lines(tmp,([c,P,V,u,[str(y)for y in v.coeffs()]]for (c,P,V,u),v in T.items()))
        tmp.replace(f)
        if only is not None:T={k:v for k,v in T.items()if k[0]==only}
    else:
        T={}
        with gzip.open(f,'rt',encoding='utf8')as fp:
            for line in fp:
                if only is not None and not line.startswith('['+str(only)+','):continue
                c,P,V,u,r=json.loads(line)
                T[c,tuple(P),tuple(V),u]=Poly([Q(x)for x in r])
    status('raw',len(T),Counter((c,k[0])for c,k,v,u in T))
    return T
def tag(c,n,mode):return root/f'{c}_{n}_{mode}'
def push62(D,A,order,base,mode='front',two_done=False):
    ctx.cap=16;order=tuple(order)
    N=len(order)+1+2*int(two_done)
    start=time.monotonic();prof=[]
    K=mzv(N);C=K.base
    for i,j in enumerate(order):
        if not A:return {},prof
        if N:
            skip=min((q for q in range(N)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),default=N)
            if skip:
                A={v:rows(y,range(skip,N+1))for v,y in A.items()}
                N-=skip;K=mzv(N);C=columns(C,range(K.r))
        status('stage',i,j,C.nrows(),len(A),N,round(time.monotonic()-start,2))
        L=Stage(D,order[i:])
        if i+1==len(order):
            ans=resolved(L,C,K,terminal(A,L),show=True)
            break
        assert all(t==1 for a in L.flags for i0,t in a),L.flags
        q=Set(D).lookup.get(L.x0)
        drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,K,drop)
        cut=base.with_name(base.name+f'_s{i}.gz')
        if cut.exists():
            A=restore(cut)
        elif len(L.order)>=6 and mode!='direct':
            try:A=native(A,L,N,1,True,limit=420000,fold=0)
            except OverflowError:A=front(A,L,N+1,1,True,physical=(i>0))
        elif len(L.order)>=5 and mode!='split':
            A=front(A,L,N+1,1,True,physical=(i>0))
        else:A=strong(A,L,N+1,1,True,limit=5)
        if not cut.exists()and len(L.order)>2:store(cut,A)
        prof.append([j,L.n,L.s,len(A),C.nrows()])
        gc.collect()
    F=pref(N)
    if two_done:
        G=expgen(lambda j:(-1)**j*(2-2**j),N)
        F=[s.expand(sum(F[k]*G[j-k]for k in range(j+1)))for j in range(N+1)]
    out={j-N:s.expand(sum(ans[i]*F[j-i]for i in range(j+1)))for j in range(N+1)}
    return {j:str(v)for j,v in out.items()if v},prof
def solve(wanted=None,mode='front'):
    N,E,ids,plan=params()
    if not (root/'raw62.gz').exists():getraw();gc.collect()
    with gzip.open(root/'raw62.gz','rt',encoding='utf8')as fp:
        colors0=sorted({int(l.split(',',1)[0][1:])for l in fp})
    cost,weights,piv,order=plan
    W=Pack(N,E,piv,len(order)+1)
    allterms=[];profile=[]
    for c in colors0:
        if wanted is not None and c not in wanted:continue
        base0=root/f'pack_{c}.json'
        if not base0.exists():
            from v20rfourzero_pack import allpack
            allpack(c);gc.collect()
        for col,n in load(base0):
            base=tag(col,n,mode);f=base.with_suffix('.json')
            if not f.exists():
                A=restore(root/f'pack_{col}_{n}.gz')
                status('begin',col,n,len(A),mode)
                v,p=push62(W.D,A,order,base,mode)
                save(f,[v,p]);del A
            v,p=load(f)
            allterms.extend([colors[col],n,0,int(h),z]for h,z in v.items())
            profile.append([col,n,p]);status('done',62,col,n,v)
            cacheclear();gc.collect()
    if wanted is None:
        obj=dict(N=N,E=E,plan=plan,ids=ids,limit=0,terms=sorted(allterms),profiles=profile)
        if outpath.exists():assert load(outpath)['terms']==obj['terms']
        else:save(outpath,obj)
        status('saved',outpath.name,len(allterms),sha256(outpath.read_bytes()).hexdigest())
if __name__=='__main__':
    if 'raw' in sys.argv:getraw()
    elif 'direct' in sys.argv:solve([int(x)for x in sys.argv[1:]if x.isnumeric()]or None,os.environ.get('RFOUR_ZERO','front'))
    else:
        from v20rfourzero_all import complete
        complete()
