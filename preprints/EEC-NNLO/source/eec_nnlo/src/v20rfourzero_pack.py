"""Pack terms at fixed H,F powers. Reduce 1+f,1+t,1+p before expanding loop polynomials."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero import *
from v20r00_taylor import addto,angular,poch,b,plus
from v20rayform import fkey,ring
from v20r00_pack import sumfast
from math import prod
def pack_groups(W,T,c,n):
    X=W.X;C=W.C
    H=next(i for i,k in enumerate(X.keys)if len(k)==5)
    F=max(range(X.n),key=lambda i:len(X.keys[i]))
    assert H!=F and len(X.keys[F])>5
    simple=[i for i,k in enumerate(X.keys)if len(k)==2]
    assert len(simple)==3
    data=defaultdict(lambda:defaultdict(dict))
    for (a,P,V,u),w in T.items():
        if P[0]>n:continue
        eta=2*u-len(W.N)-sum(V)
        k=W.conv((0,)*8+V+(eta,-u),True)
        assert k[H]==eta and k[F]==-u
        addto(data[P,u][eta],k,w)
    jobs=defaultdict(list);counts=Counter()
    for (P,u),U in data.items():
        V=defaultdict(dict)
        for (j,p),w in angular(W.N,P,n-P[0]).items():
            addto(V[j],W.conv(p+(0,-j)),w*(poch(u+j,-1)*b))
        for j,B in V.items():
            R0=W.build({k:W.series(w) for k,w in B.items()if w})
            if not R0:continue
            f,v=R0
            for eta,Q0 in U.items():
                e,y=W.build({k:x.coeffs() for k,x in Q0.items()})
                key=eta,u+j
                jobs[key].append((plus(e,f),v,y))
                counts[key]+=len(v)*len(y)
    status('pack groups',c,n,len(data),len(jobs),counts.most_common(5))
    del data
    def mul0(parts):
        low=tuple(map(min,zip(*(e for e,v,y in parts))))
        def gen():
            for e,v,y in parts:
                d=tuple(h-g for h,g in zip(e,low))+(0,)
                p=v*y
                if any(d):p*=C.term(1,d)
                yield p
        return low,sumfast(gen())
    for key in sorted(jobs):
        e,p=mul0(jobs.pop(key))
        if not p:continue
        p=p%(W.B**(W.K+1))
        if not p:continue
        sizes=[len(p)]
        for j in simple:
            if p.degrees()[j]==0:continue
            y=C.gens()[j]-W.rules[j]
            assert abs(int(y.leading_coefficient()))==1
            p=p%y
            if not p:break
            sizes.append(len(p))
        if not p:continue
        if max(sizes)>40000:status('fold',key,sizes)
        yield e,p
def bounded(W,c,n,T):
    path=root/f'pack_{c}_{n}.gz'
    def lines():
        yield [W.K+1,1]
        seen=0
        for e,p in pack_groups(W,T,c,n):
            values=defaultdict(list)
            for k,v in p.terms():values[plus(e,tuple(map(int,k[:-1])))].append([int(k[-1]),str(v)])
            seen+=len(values)
            yield from values.items()
        status('compressed',c,n,seen)
    tmp=path.with_suffix('.part')
    save_lines(tmp,lines())
    tmp.replace(path)
def allpack(c):
    N,E,ids,plan=params()
    W=Pack(N,E,plan[2],len(plan[-1])+1)
    T=getraw(c)
    blocks=sorted(set((c,n)for _,P,_,_ in T for n in range(P[0],1)))
    for _,n in blocks:
        path=root/f'pack_{c}_{n}.gz'
        if path.exists():continue
        if (c,n)==(0,-1):
            # Preserve this small comparison table before any coordinate identities.
            orig=W.compact_order;W.compact_order=()
            store(path,W.packed(T,-1)[c,n]);W.compact_order=orig
        else:bounded(W,c,n,T)
    save(root/f'pack_{c}.json',blocks)
if __name__=='__main__':
    for x in sys.argv[1:]:
        allpack(int(x));angular.cache_clear();gc.collect()
