"""Reduce each entire polynomial before adding any new denominators."""
from v20endFApolered import *
from v20rayform import mul,plus
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import v20endFAvert

def engine():
    spec=spec_from_file_location('_ray_poly_instance',v20endFAvert.__file__)
    V=module_from_spec(spec)
    spec.loader.exec_module(V)
    return V

def basis(D,J):
    # Remaining variables in the order y,t,[second ray],[first ray],b.
    C=K if tuple(J)==(1,4) else Ring.get(tuple('z'+str(i)for i in J)+('b',))
    q=[C.constant(0)]*12
    for i,v in zip(J,C.gens()):q[i]=v
    fs=Set(D)
    A=tuple(pp(k).compose(*q)for k in fs.keys)
    assert all(a!=0 for a in A)
    return C,A,fs

class Layer:
    def __init__(self,L,variables):
        self.L=L
        self.input=basis(L.D,variables)
        self.output=basis(L.outconn,variables[:-1])
        C,A,F=self.output
        self.engine=V=engine()
        V.set_polynomial_ring(C,A)
        # Use the same normalized root differences as the direct ray recurrence.
        R=Reduction(L,cap-1)
        M=self.M=V.Vertical.__new__(V.Vertical)
        M.s=L.s
        M.baseL=L.s
        M.baseR=L.s+1
        M.M=[V.sparse(m)for m in L.M]
        M.right=V.sparse(L.right)
        M.pos=R.act
        M.passive=R.hold
        M.lead=R.powers
        M.delta=R.delta
        self.proj=[V.sparse(m)for m in (*R.E[:L.s],R.H0,R.H1)]
        assert all(j is not None for j in M.pos)
        R.frac.cache_clear()
        R.ends.cache_clear()
        R.red.cache_clear()

    def collect(self,W):
        C,A,_=self.input
        T=defaultdict(dict)
        for d,M in W.items():
            for h,row in enumerate(M.tolist()):
                for j,c in enumerate(row):
                    if c:T[j].setdefault(d,{})[(0,)*(len(C.gens())-1)+(h,)]=c
        @lru_cache(None)
        def den(p):return prod((a**k for a,k in zip(A,p)if k),start=C.constant(1))
        out={}
        for j,S in T.items():
            base=tuple(min(0,min(q))for q in zip(*S))
            Z=sum((den(tuple(i-k for i,k in zip(d,base)))*C.from_dict(f)for d,f in S.items()),C.constant(0))
            if not Z:continue
            out[j]=reducep(Z,base,A)
        return out

    def __call__(self,W,debug=False):
        V=self.engine
        C,A,F=self.output
        # Clear all positive root powers in the numerator at this level.
        inp=[]
        for j,(d,p) in W.items():
            d=list(d)
            for i,k in enumerate(d):
                if k>0:
                    p*=self.input[1][i]**k
                    d[i]=0
            G=defaultdict(dict)
            for m,v in p.terms():
                m=tuple(map(int,m))
                G[m[-2]][m[:-2]+(m[-1],)]=v
            inp.append((j,d,{k:C.from_dict(T) for k,T in G.items()}))
        P=self.M.apart(dict(rows=inp))
        if debug:print('  poly',self.L.j,V.summary(P),flush=True)
        T=self.M.reduce(P)
        U=V.empty
        for i,t in T.items():
            U=V.merge(U,V.action(t,self.proj[i],False))
        d,R=U
        if debug:print('  after',len(R),sum(map(len,R.values())),flush=True)
        return {j:reducep(p,d,A)for j,p in R.items()if p}

def run2(st,keys):
    i,j=st[0].j,st[1].j
    L=Layer(st[0],(1,4,j,i))
    M=Layer(st[1],(1,4,j))
    old=M.output[-1]
    ix=[old.lookup.get(k)for k in keys]
    def call(W,debug=False):
        H=L.collect(W)
        U=L(H,debug)
        Z=M(U,debug)
        return {c:(tuple(k[i]if i is not None else 0 for i in ix),f)for c,(k,f)in Z.items()}
    return call

def evaluate4(idx,case,color=4,show=False,limit=0,supplied=None):
    assert idx in (60,62,63,660,661,760,762,763,770,771)
    start=perf_counter()
    Z,S,keys=systems(case,idx in (62,763))
    R=raw(idx,color,case)if supplied is None else supplied
    T=split(case,idx,R,S)
    Q0=Mat(cap,1)
    Q0[0,0]=1
    V=defaultdict(list)
    size=S[1][2].nrows()
    left,right=[run2(s[0],keys)for s in S]
    print('poly initial',idx,case,color,len(T),flush=True)
    for i,(key,X)in enumerate(T.items()):
        B=right({key:Q0},show and i==0)
        A=left(X,show and i==0)
        if show:print('block',i,len(A),len(B),round(perf_counter()-start,3),flush=True)
        for j,(u,p)in A.items():
            for k,(v,q)in B.items():
                g=trunc(p*q)
                if g:V[j*size+k].append((tuple(m+n for m,n in zip(u,v)),g))
        if idx==763 and (i+1)%12==0:
            V=defaultdict(list,{j:[item]for j,item in combine(V,keys).items()})
            print('merged',idx,color,case,i+1,len(T),len(V),round(perf_counter()-start,1),flush=True)
        if limit and i+1>=limit:return combine(V,keys)
    H=combine(V,keys)
    V.clear()
    print('coalesced',idx,case,color,len(H),sum(len(P)for u,P in H.values()),round(perf_counter()-start,2),flush=True)
    if idx==763:
        path=results/f'v20endFApole_{idx}_{case}_{color}.json'
        assert not path.exists()
        with path.with_suffix('.part').open('w',encoding='utf8')as out0:
            out0.write(json.dumps(dict(index=idx,case=case,color=color,keys=[str(pp(k))for k in keys]))[:-1]+',"rows":[')
            for i,(j,(d,P)) in enumerate(H.items()):
                if i:out0.write(',')
                row=[j,d,[[list(map(int,m)),str(c)]for m,c in P.terms()]]
                out0.write(json.dumps(row,separators=(',',':')))
            out0.write(']}\n')
        path.with_suffix('.part').replace(path)
        return H
    out=dict(index=idx,case=case,color=color,keys=[str(pp(k))for k in keys],
             rows=[[j,d,[[list(map(int,m)),str(c)]for m,c in P.terms()]]for j,(d,P)in H.items()])
    path=results/f'v20endFApole_{idx}_{case}_{color}.json'
    if path.exists():
        old=json.loads(path.read_text(encoding='utf8'))
        A=atoms(keys)
        B={j:(tuple(d),K.from_dict({tuple(m):Q(v)for m,v in p}))for j,d,p in old['rows']}
        same=combine({j:[B.get(j,((0,)*len(keys),C0)),(H[j][0],-H[j][1])]for j in H},keys)
        assert set(B)==set(H)and not same,('rational discrepancy',len(B),len(H),len(same))
        print('verified',idx,case,color,flush=True)
    else:path.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    return H

if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:evaluate4(*map(int,arg.split(',')),show=True)
