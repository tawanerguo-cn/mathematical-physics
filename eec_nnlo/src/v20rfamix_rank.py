"""Use K=B(1+t+t*y)-1 and Z=B*(1+t)-1 to leave two spectator powers."""
from collections import defaultdict
from functools import lru_cache
from math import prod
from time import perf_counter
from v20rfamix_pack import P,R,run2,split,sys,gc
from v20rfamix_ang import raw,results,target
from v20rfamix_run import initialize
import json

def resident():
    if sys.platform!='win32':return 0
    import ctypes as ct
    a=(ct.c_size_t*10)()
    process=ct.windll.kernel32.GetCurrentProcess
    process.restype=ct.c_void_p
    handle=ct.c_void_p(process())
    try:
        if not ct.windll.psapi.GetProcessMemoryInfo(handle,ct.byref(a),ct.sizeof(a)):return 0
    except OSError:
        return 0
    return int(a[2]//1048576)

def chunks(poly):
    # Most entries start at a positive b power. Only pairs with i+j<8
    # can enter the requested finite coefficient of b^-7 times the period.
    if poly and poly.degrees()[2]>=8:poly=P.trunc(poly)
    accum=P.C0
    out=[]
    for i in range(8):
        w=poly%(P.b0**(i+1))if i<7 else poly
        if w!=accum:
            out.append((i,w-accum))
            accum=w
        if w==poly:break
    return out

def pairs(A,B,check=False):
    B0={j:chunks(v)for j,(d,v)in B.items()}
    for j,(u,p)in A.items():
        p0=chunks(p)
        for k,(v,q)in B.items():
            val=P.C0
            for i,t in p0:
                for h,w in B0[k]:
                    if i+h>=8:break
                    val+=t*w
            if check:assert val==P.trunc(p*q)
            if val:yield j,k,P.plus(u,v),val

def unpack(C,obj):
    if not isinstance(obj,bytes):return obj
    import marshal,zlib
    return C.from_dict({m:P.Q(n,d)for m,n,d in marshal.loads(zlib.decompress(obj))})

class Source:
    """Keep frequent polynomials resident, and compress the tail losslessly."""
    budget=2700000
    def __init__(self,C):
        self.C=C
        self.terms=self.compressed=0
    def ingest(self,W):
        out={}
        for j,(d,p)in W.items():
            self.terms+=len(p)
            if self.terms>self.budget and len(p)>=50:
                import marshal,zlib
                encoded=zlib.compress(marshal.dumps([(tuple(map(int,m)),int(q.p),int(q.q))
                                               for m,q in p.terms()]),1)
                if self.compressed==0:assert unpack(self.C,encoded)==p
                self.compressed+=len(p)
                out[j]=d,encoded
            else:out[j]=d,p
        return out

class Accumulator:
    """Exactly one running numerator per tensor component."""
    def __init__(self,keys):
        self.data={}
        self.keys=keys
        A=P.atoms(keys)
        @lru_cache(128)
        def den(v):
            return prod((a**i for a,i in zip(A,v)if i),start=P.C1)
        self.den=den
    def include(self,index,d,p):
        if index not in self.data:
            self.data[index]=d,p
            return
        h,g=self.data.pop(index)
        if d==h:
            self.data[index]=d,p+g
            return
        u=tuple(map(min,d,h))
        a=tuple(i-j for i,j in zip(d,u))
        c=tuple(i-j for i,j in zip(h,u))
        self.data[index]=u,(p*self.den(a)+g*self.den(c))
    def done(self):
        A=P.atoms(self.keys)
        while self.data:
            j,(u,p)=self.data.popitem()
            if p:yield j,P.reducep(p,u,A)

def weighted_terms(C,A,summands,atoms):
    # Pair denominators with matching dense letters first. At most one
    # partial polynomial is kept at each level of the binary tree.
    ids=sorted(range(len(A)),key=lambda i:-len(A[i]))
    data=sorted(summands,key=lambda row:tuple(row[0][i]for i in ids))
    def combine(q,w):
        c,p=q;d,r=w
        if c==d:return c,p+r
        v=tuple(map(min,c,d))
        if c!=v:p*=atoms(tuple(i-j for i,j in zip(c,v)))
        if d!=v:r*=atoms(tuple(i-j for i,j in zip(d,v)))
        return v,p+r
    tail={}
    for d,p,v in data:
        u=(d,unpack(C,p)*v)
        j=0
        while j in tail:
            u=combine(tail.pop(j),u)
            j+=1
        tail[j]=u
    out=None
    for j in sorted(tail):
        out=tail[j]if out is None else combine(out,tail[j])
    return out

class Spectators:
    def __init__(self,S,case):
        right=P.Set(S[1][0][0].D)
        self.slots={i:right.lookup[P.fkey(P.alphabet(case)[i])]for i in (6,9,11,12,13,14,15)}
        self.N=right.n
        self.S=S
    def powers(self,d):
        a=tuple(d[i]for i in self.slots.values())
        assert d==self.key(a)
        return a
    def key(self,g):
        d=[0]*self.N
        for i,t in zip(self.slots.values(),g):d[i]=t
        return tuple(d)
    def compress(self,data):
        from flint import fmpq_mpoly_ctx
        L=fmpq_mpoly_ctx.get(('B','s','y','t'))
        B,s,y,t=L.gens()
        Z=B*(1+t)-1;K=Z+B*y*t
        factors=(B,s,Z,K,K+s*Z,1+B*y+s,1+s)
        dct={k:self.powers(k)for k in data}
        a=tuple(min(v)for v in zip(*dct.values()))
        assert a[2]>=0
        out=defaultdict(dict)
        for k,d in dct.items():
            P0=prod((v**(i-j)for v,i,j in zip(factors,d,a)if i>j),start=L.constant(1))
            for (bb,ss,yy,tt),v in P0.terms():
                key=self.key((a[0]+int(bb),a[1]+int(ss),*a[2:]))
                out[key].setdefault(k,{})[int(yy),int(tt)]=v
        return out

def archive(idx,case,c,H,keys):
    path=target/f'v20endFApole_{idx}_{case}_{c}.json'
    assert not path.exists()
    with path.with_suffix('.part').open('w',encoding='utf8')as f:
        f.write(json.dumps(dict(index=idx,case=case,color=c,keys=[str(P.pp(k))for k in keys]))[:-1]+',"rows":[')
        for h,(j,(d,p))in enumerate(H.items()):
            if h:f.write(',')
            row=[j,d,[[list(map(int,m)),str(v)]for m,v in p.terms()]]
            f.write(json.dumps(row,separators=(',',':')))
        f.write(']}\n')
    path.with_suffix('.part').replace(path)

def evaluate(idx,case,c,supplied,show=False,limit=0,face=False):
    tic=perf_counter()
    if face:S,keys=R.sides0()
    else:Z,S,keys=P.systems(case,True)
    T=split(case,idx,supplied,S)
    geometry=Spectators(S,case)
    combinations=geometry.compress(T)
    st=S[0][0]
    if face:
        L=P.Layer(st[0],(1,4,0));M=L
    else:
        i,j=st[0].j,st[1].j
        L=P.Layer(st[0],(1,4,j,i));M=P.Layer(st[1],(1,4,j))
    C,A,F=L.input
    ix=[M.output[-1].lookup.get(k)for k in keys]
    print('compressed',len(T),len(combinations),sum(map(len,combinations.values())),round(perf_counter()-tic,2),flush=True)
    source=Source(C)
    collected={}
    while T:
        k,W=T.popitem()
        collected[k]=source.ingest(L.collect(W))
    print('input',source.terms,source.compressed,round(perf_counter()-tic,2),resident(),flush=True)
    Q0=P.Mat(P.cap,1);Q0[0,0]=1
    right=run2(S[1][0],keys)
    size=S[1][2].nrows()
    V=Accumulator(keys)
    from collections import Counter
    remaining=Counter(k for m in combinations.values()for k in m)
    @lru_cache(128)
    def atoms(d):
        return prod((a**i for a,i in zip(A,d)if i),start=C.constant(1))
    for ia,(k,H)in enumerate(sorted(combinations.items(),key=lambda a:len(a[1]))):
        old=perf_counter()
        T=defaultdict(list)
        for key,val in H.items():
            v=C.from_dict({(a,b)+(0,)*(len(C.gens())-2):q for (a,b),q in val.items()})
            for j,(e,p)in collected[key].items():T[j].append((e,p,v))
            remaining[key]-=1
            if not remaining[key]:del collected[key]
        merge={}
        for j,D in T.items():
            base,h=weighted_terms(C,A,D,atoms)
            if h:merge[j]=P.reducep(h,base,A)
        T.clear()
        a=perf_counter()
        mid=L(merge)
        b=perf_counter()
        final=mid if face else M(mid)
        U={j:(tuple(u[i]if i is not None else 0 for i in ix),p)for j,(u,p)in final.items()}
        e=perf_counter()
        B=right({k:Q0})
        f=perf_counter()
        for j,x,d,w in pairs(U,B,check=ia==0):V.include(j*size+x,d,w)
        if (ia+1)%8==0:
            for op in (L,M):op.engine.monom.cache_clear()
        print('rank',case,c,ia+1,len(combinations),len(H),[sum(len(p)for d,p in K.values())for K in (merge,mid,U,B)],
              [round(j-i,2)for i,j in zip((old,a,b,e,f,tic),(a,b,e,f,perf_counter(),perf_counter()))],resident(),flush=True)
        if limit and ia+1>=limit:return
    Z=dict(V.done())
    print('completed',len(Z),sum(len(p)for d,p in Z.values()),round(perf_counter()-tic,2),flush=True)
    if face:return Z,S,keys
    path=target/f'v20endFApole_{idx}_{case}_{c}.json'
    if path.exists():
        data=json.loads(path.read_text('utf8'))
        ref={j:(tuple(k),P.K.from_dict({tuple(m):P.Q(q)for m,q in p if m[2]<P.cap}))for j,k,p in data['rows']}
        assert data['keys']==[str(P.pp(k))for k in keys]
        assert ref.keys()==Z.keys()
        delta=P.combine({j:[(u,p),(ref[j][0],-ref[j][1])]for j,(u,p)in Z.items()},keys)
        assert not delta,len(delta)
        print('exact match',idx,case,c,flush=True)
    else:archive(idx,case,c,Z,keys)
    return Z

def runface(c,verify=False):
    from v20rfamix_face import face
    from v20rfamix_run import W,E
    idx=781
    final=target/f'v20endFApoleexact_{idx}_1_{c}.json'
    if final.exists()and not verify:return
    R.results=W.results=E.results=target
    Z,S,keys=evaluate(idx,1,c,face(c),face=True)
    F=[]
    if Z:
        Y=R.Vertical(1,True,S,keys)
        T={'rows':[[j,k,[(tuple(map(int,i)),v)for i,v in p.terms()]]for j,(k,p)in Z.items()]}
        B=Y.reduce(Y.apart(T))
        H=R.Horizontal(Y)
        rows=[[i,u,[[k,[[list(map(int,m)),str(v)]for m,v in p.terms()]]for k,p in X.items()]]for i,(u,X)in B.items()]
        F=R.coefs(H.reduce(H.apart(H.input(rows))))
    path=target/f'v20endFAhor_{idx}_1_{c}.json'
    if path.exists():
        ref=[d for d in json.loads(path.read_text('utf8'))if d[2]<8]
        assert ref==F
        print('exact horizontal agreement',c,len(ref),flush=True)
        if final.exists():return
    if F:
        path.write_text(json.dumps(F,separators=(',',':'))+'\n',encoding='utf8')
        R.formwords(idx,1,c,chart=H)
        return R.exact(idx,1,c)
    if not final.exists():
        final.write_text(json.dumps(dict(color=c,powers=list(range(-7,1)),b=['0']*8))+'\n',encoding='utf8')

if __name__=='__main__':
    initialize('--fast'in sys.argv)
    from v20rfamix_ang import harmonic
    P.evaluate4=evaluate
    for arg in sys.argv[1:]:
        if arg.startswith('--'):continue
        case,c=map(int,arg.split(','))
        if case==-2:runface(c,'--check'in sys.argv)
        elif '--check'in sys.argv:evaluate(763,case,c,raw(case,c))
        else:harmonic(case,c)
        gc.collect()
