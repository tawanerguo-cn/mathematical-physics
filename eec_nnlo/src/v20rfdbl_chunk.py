"""Linear ray reduction in small chunks, retaining exact checkpoints."""
from v20rfdbl_pack import *
from v20rfdbl import results
from v20rayform import Mat
from v20jseven_forward import add
from hashlib import sha256
from v20rfdbl_sparse import Sparse,small_chunk
import gzip,json

def write(file,A):
    temp=file.with_suffix('.partial')
    Z=next(iter(A.values()))
    with gzip.open(temp,'wt',encoding='utf8',compresslevel=2)as f:
        f.write(json.dumps((Z.nrows(),Z.ncols()))+'\n')
        for k,v in A.items():
            data=v.items()if isinstance(v,Sparse)else [(j,int(c.p),int(c.q))for j,c in enumerate(v.entries())if c]
            f.write(json.dumps((k,data),separators=(',',':'))+'\n')
    temp.replace(file)

def read(file,pack=False):
    with gzip.open(file,'rt',encoding='utf8')as f:
        n,m=json.loads(next(f))
        out={}
        for line in f:
            k,a=json.loads(line)
            if pack:
                out[tuple(k)]=Sparse.from_items(n,m,a)
                continue
            v=Mat(n,m)
            for j,p,q in a:v[j//m,j%m]=Q(p,q)
            out[tuple(k)]=v
    return out

def chunk(U,L,size):
    W={}
    t=monotonic()
    while U:
        V={}
        for _ in range(min(size,len(U))):
            k,v=U.popitem()
            V[k]=v.dense()if isinstance(v,Sparse)else v
        for key,val in fast(V,L).items():add(W,key,val)
        print('chunk',len(U),len(W),round(monotonic()-t,2),flush=True)
    return {k:v for k,v in W.items()if v}

def compute_chunk(index,key,V,mode="plain",early_u=False):
    c,I,p,J=key
    D,E,order,signed=prepare(key,V)
    if early_u:
        assert not signed and I[0]==11 and p==(1,2) and J
        order=(4,2,3,8,0,9)
    rays=audit(D,E,list(order),False)
    assert not any(v[1]==0 and v[2]<=0 for v in rays)
    N=len(order)+1
    Z=mzv(N);C=Z.base
    A=vectors(E,N)
    start=monotonic()
    token=sha256(str((key,V,order)).encode('ascii')).hexdigest()[:10]
    def path(n):
        return results.parent/'build'/f'v20rfdbl_{index}_{token}_{n}.gz'
    checkpoint=max([0]+[n for n in (2,3,4)if path(n).is_file()])
    print('index',index,order,'resume',checkpoint,flush=True)
    meta={}
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        if signed and i==len(order)-1:break
        if i==3 and i>=checkpoint and mode=='compact'and len(A)>6000:
            from v20rfdbl_projective import compact
            A=compact(A,D,L.order,True)
        if i==3 and isinstance(next(iter(A.values())),Sparse)and len(A)<=11000:
            A={k:v.dense()for k,v in A.items()}
        if i==4 and len(A)>1500:
            from v20jseven_forward import bivariate
            A=bivariate(A,D,L.order)
            write(path('4b'),A)
            gc.collect()
        k=Set(D).lookup.get(L.x0)
        if i<checkpoint:
            state=json.loads(path(checkpoint).with_suffix('.json').read_text(encoding='utf8'))
            drop=state[i]
        else:drop=k is None or all(u[k]>=0 for u in A)
        meta[i]=drop
        D,C=L.advance(C,Z,drop)
        if i<checkpoint:
            if i==checkpoint-1:
                A=read(path('4b')if checkpoint==4 and path('4b').exists()else path(checkpoint),pack=(checkpoint in (2,3)and mode=='compact'))
            continue
        print('stage',j,len(A),L.n,L.s,drop,round(monotonic()-start,1),flush=True)
        if len(L.order)==2:
            import v20rfsplit as split_engine
            from unittest.mock import patch
            print('endpoint bands',[(min(v),max(v))for v in zip(*A)],flush=True)
            with patch.object(split_engine,'split',split_engine.packsplit):
                A=split_engine.strong(A,L,N+1,1,True)
        elif len(L.order)==5 and len(A)>28000:
            A=small_chunk(A,L,10200)
        elif len(L.order)==4 and (len(A)>87000 or isinstance(next(iter(A.values())),Sparse)):
            A=small_chunk(A,L,9200)
        elif len(L.order)==4 and len(A)>20000:A=chunk(A,L,11500)
        elif len(L.order)==3 and mode in ('compact','strong'):
            from v20rfsplit import strong
            A=strong(A,L,N+1,1,True)
        elif len(L.order)==3 and len(A)>11000:A=chunk(A,L,5200)
        else:A=fast(A,L,True)
        if i+1 in (2,3,4):
            path(i+1).with_suffix('.json').write_text(json.dumps(list(meta.values())),encoding='utf8')
            write(path(i+1),A)
    extra={}
    if signed:
        h=terminal(A,L,True)
        raw=close(L,C,Z,h,show=True,details=extra)
    else:
        for powers in A:
            assert all(not v or len(f)==1 for v,f in zip(powers,Set(D).keys))
        raw=coefficients(sum(A.values(),zero(N+1,C.nrows())),C,Z,N)
    W=normalise(raw,len(order))
    obj=dict(color=colors[c],I=I,p=p,J=J,count=len(V),order=order,signed=signed,chunked=True,
                ray_count=len(rays),bad_rays=[],**extra,b={str(i):str(v)for i,v in W.items()if v})
    if filename(1,'one_'+str(index)).exists():
        assert load(1,'one_'+str(index))['b']==obj['b']
        save(1,'one_'+str(index)+'_checked',obj)
    else:save(1,'one_'+str(index),obj)
    print('done',index,obj['b'].get('-3'),round(monotonic()-start,1),flush=True)

if __name__=='__main__':
    import sys
    from v20rfguard import guard
    guard(940)
    G=list(groups(1).items())
    for i in [int(k)for k in sys.argv[1:]if k.isdigit()]:
        mode=next((k for k in sys.argv[1:]if k in ('plain','strong','compact')),'plain')
        compute_chunk(i,*G[i],mode,'early'in sys.argv)
        gc.collect()

