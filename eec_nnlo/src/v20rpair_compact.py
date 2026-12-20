"""File-backed exact Laurent version of the Schur push (large x powers)."""
from v20rpair_fast import build,compute,setup,rational,results
from v20rpair_euler import *
from v20rvjet_fastpush import FastEuler
from v20rvjet_euler import factor,monscale,addterm
import struct,sys,math,gzip
codes=struct.Struct('<30b8q')
def prepared(n,sev,key):
    return cv(rational(key)/(32*math.factorial(n-1)**2*b**int(sev)))
@lru_cache(None)
def shift(key):
    return key[:7]+(key[7:8 if key[10]else 10],)
@lru_cache(None)
def element(i,u):
    c,L=factor(pieces[i])
    return c**u,monscale(L,u)
def encoded(raw):
    cache={}
    T={}
    for m,w in raw.items():
        if not w.length():continue
        c=Q(1);lst=[]
        for i,u in enumerate(m):
            if u:
                a0,g=element(i,u)
                c*=a0;lst+=g
        p=tuple(sorted(lst))
        addterm(T,(p,0),c*w)
    return T
def blocks(n,c,src):
    t0=time.time()
    coeff={}
    M=[{},{}]
    for file in src:
        with file.open('rb')as f:
            while chunk:=f.read(codes.size*5000):
                for r in codes.iter_unpack(chunk):
                    mk=r[:11];g=coeff.get(mk)
                    if g is None:
                        g=coeff[mk]=prepared(n,mk[10],shift(mk))
                    ex=(0,)+r[11:30 if mk[10]else 26]
                    v=Series(list(r[30:]),prec=NQ)*g
                    addterm(M[mk[10]],ex,v)
    print('group',n,c,len(coeff),list(map(len,M)),round(time.time()-t0,1),flush=True)
    for sev in (0,1):
        v=M[sev]
        if not v:continue
        Z=encoded(v);v.clear()
        print('packed',n,c,sev,shape(Z),round(time.time()-t0,1),flush=True)
        yield sev,Z
def first(op,T):
    # Take out all factors containing h before the t push.  They are constant
    # for this integral.  This prevents forming a common denominator in h.
    from v20rvjet_euler import degrees,names
    j=names.index('h')
    D=defaultdict(dict)
    for (p,k),v in T.items():
        ext=tuple((i,n)for i,n in p if degrees[i][j])
        rem=tuple((i,n)for i,n in p if not degrees[i][j])
        D[ext][rem,k]=v
    out={};del T
    for w,V0 in sorted(D.items(),key=lambda a:-len(a[1])):
        with contextlib.redirect_stdout(None):Z=op.run(V0)
        for (p,k),v in Z.items():
            addterm(out,(tuple(sorted(w+p)),k),v)
        V0.clear()
    return out
def post(n,c,sev,T,verify=False):
    G,I=matrices(sev)
    tm=time.time()
    for xp in G:
        from v20rpair_h import Mobius,Mixed
        op=Mobius(xp)if xp.name=='h' else Mixed(xp)
        if xp.name=='Y':T=first(op,T)
        else:
            with contextlib.redirect_stdout(None):
                T=op.run(T)
        print('pass',c,xp.name,shape(T),round(time.time()-tm,1),flush=True)
        for method in (op.partial,op.decompose,op.edge,op.coeff):method.cache_clear()
    out=I.contract({k:Series([0]+v.coeffs()[:7],prec=NQ)for k,v in T.items()})
    val=norm(n,sev,{k-1:v for k,v in out.items()if k>-6})
    path=results/f'v20rpair_{n}_schur_part{c}_{int(sev)}.json'
    if verify:
        ref=json.loads(path.read_text(encoding='utf8'))
        diff={k:s.expand(w-s.sympify(ref[str(k)]))for k,w in val.items()}
        assert not any(diff.values()),diff
    else:path.write_text(json.dumps(val,indent=2,default=str)+'\n',encoding='utf8')
    print('finish',n,c,sev,val[-4],val[-3],round(time.time()-tm,1),flush=True)
    return val
def use(n,c,src):
    for sev,T in blocks(n,c,src):
        post(n,c,sev,T)
        T.clear()
if __name__=='__main__':
    n=int(sys.argv[1])
    for c in map(int,sys.argv[2:]):
        path=build/f'v20rpair_{n}_{c}.bin'
        if not path.exists():
            source=build/f'v20rpair_{n}.txt'
            if not source.exists():source=setup(n)
            path=compute(n,c,source)
        use(n,c,[path])
