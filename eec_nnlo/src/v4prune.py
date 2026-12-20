"""Exact lower bounds on the orders of complete fixed-angle kernels at their faces.
Use all numerator supports, all Laplacians, and energies of surviving detectors.
The unpruned algorithm in v4direct is recovered when no bounds are installed.
"""
import v4direct as d
from v4certificate import *
from functools import lru_cache
def supports(arr):
    by=defaultdict(set)
    for c,x,M,T in arr:
        for e,E,*_ in T:by[tuple(x),tuple(M)].add(tuple(e)+tuple(E))
    return [(x,M,np.array(sorted(q),dtype=np.int32)) for (x,M),q in by.items()]
def orders(name,R,Sup,individual=False):
    n,h,t,j=parse(name);k=n-2;edges=tuple(combinations(range(n),2))
    V=np.cumsum(R[:,k:k+max(h)],axis=1)
    s=np.stack([sum((R[:,l-2] for l in ab if l>=2),start=np.zeros(len(R),dtype=np.int64))+(V[:,i-1] if i else 0)
                for ab,i in zip(edges,h)],axis=0)
    u=s.min(axis=0)
    s=s-u
    @lru_cache(None)
    def mass(m):
        return np.min([q for ab,q in zip(edges,s) if ((m>0 and all(m>>a&1 for a in ab)) or
                     (m<0 and (-m).bit_length()-1 in ab))],axis=0)
    X=[mass(-(1<<i)) for i in range(n)]
    def close(i,l):
        if i==l:return True
        return s[edges.index(tuple(sorted((i,l))))]>X[i]+X[l]
    measure=np.full(len(R),1000,dtype=np.int64)
    per_pair=[];population=[];eps0=[]
    for i,l in edges:
        assert np.all(s[edges.index((i,l))]>=X[i]+X[l])
        two=np.all([((X[q]>0)|close(q,i)|close(q,l)) for q in range(n)],axis=0)
        per_pair.append(np.where(two|close(i,l),1000,X[i]+X[l]))
        measure=np.minimum(measure,per_pair[-1])
    # Include every allowed metric contraction, since shifts can vanish faster than F.
    if t:
        a=[R[:,i] for i in range(R.shape[1]-len(t),R.shape[1])]
        a.insert(j,np.zeros(len(R),dtype=np.int64))
        M=canon_masks(t)
        f=np.min([a[i]+a[l]+mass(M[i]^M[l]) for i,l in combinations(range(len(M)),2) if (M[i]^M[l]).bit_count()>=2],axis=0)
    else:f=0
    @lru_cache(None)
    def shifts(M):
        b=a if M==canon_masks(t) else a[::-1]
        L=[np.minimum.reduce([b[w] for w,m in enumerate(M) if m>>i&1]) if M[-1]>>i&1 else np.full(len(R),1000,dtype=np.int64) for i in range(n)]
        U=np.minimum.reduce([r+L[i]+L[l] for (i,l),r in zip(edges,s)])
        V=[np.minimum.reduce([r+L[sum(ab)-i] for ab,r in zip(edges,s) if i in ab]) for i in range(n)]
        return [U,*V]
    @lru_cache(None)
    def cost(M,E):
        if not E:return np.zeros(len(R),dtype=np.int64)
        val=sum(x*r for x,r in zip(E,shifts(M)))
        z,*b=E
        if z:val=np.minimum(val,f+cost(M,(z-1,*b)))
        for (i,l),r in zip(edges,s):
            if b[i] and b[l]:
                B=b.copy();B[i]-=1;B[l]-=1
                val=np.minimum(val,f+r+cost(M,(z,*B)))
        return val
    gain=np.full(len(R),1000,dtype=np.int64)
    naive=np.full(len(R),1000,dtype=np.int64)
    cols=s.astype(np.int32)
    for ext,M,W in Sup:
        base=-sum((mass(m) for m in ext),start=np.zeros(len(R),dtype=np.int64))
        naive=np.minimum(naive,base)
        Y=W[:,:len(edges)]@cols
        if t:
            uniq,ids=np.unique(W[:,len(edges):],axis=0,return_inverse=True)
            Y+=np.stack([cost(M,tuple(e)) for e in uniq])[ids.ravel()]
        if individual:
            population.append(base+Y)
            # A Pochhammer zero for every possible m, even the maximal one.
            eps0.append((len(M)-2>W[:,len(edges)]+W[:,len(edges)+1:].sum(axis=1)//2) if t else np.zeros(len(W),dtype=bool))
        gain=np.minimum(gain,base+Y.min(axis=0))
    if individual:
        # On a coordinate intersection hard legs are the intersection of hard
        # sets. Directions agree there if they agree on any incident face.
        clusters=np.stack([np.stack([(X[q]>0)|close(q,i)|close(q,l) for q in range(n)]) for i,l in edges])
        cover=clusters.transpose(0,2,1).astype('int64') @ (1<<np.arange(n))
        return np.vstack(population)-naive,np.vstack(per_pair),np.concatenate(eps0),cover
    assert np.all(gain>=naive)
    return np.minimum(32,2*(gain-naive)),np.minimum(32,2*measure)
def run(arc):
    sup={g:supports(q) for g,q in arc.items()};ds=defaultdict(set)
    d.data_for(arc)
    for n in (4,5):
        for o,q,h in angles(n):ds[n,h].add(tuple(1+len(drop) for i,drop in q))
    out={};stats=defaultdict(lambda:defaultdict(Counter));powers=defaultdict(lambda:defaultdict(Counter))
    for i in range(6):
        with open(ROOT/f'build/v4cells{i}') as f:
            for line in open(ROOT/f'build/v4fan{i}'):
                name,w,dim,num,*_=line.split()
                n,h,t,j=parse(name);g=group(name);key=g+''.join(map(str,t));dim=int(dim);num=int(num)
                R=np.array([next(f).split()[2:] for k in range(num)],dtype=np.int64)
                V,I=np.unique(R.reshape(-1,dim),axis=0,return_inverse=True)
                I=I.reshape(num,dim)
                B=slope(name,V)
                A=np.minimum.reduce([d.pol.intercept(name,V,q) for q in ds[n,h]])+B
                c,m=orders(name,V,sup[key])
                for label,H in [('before',A),('trace',A+c),('angle',A+c+m)]:
                    stats[g][label].update(map(int,H))
                    powers[g][label].update(map(int,(H[I]<=0).sum(axis=1)))
                out[name]=[[list(map(int,row)),int(z)] for row,z in zip(V,c+m) if z]
        print(i,{k:[sum(v for u,v in s[l].items() if u<=0) for l in s] for k,s in stats.items()},flush=True)
    import gzip,hashlib
    obj=dict(sha256=hashlib.sha256((ROOT/'results/v4direct.gz').read_bytes()).hexdigest(),summary=stats,simultaneous=powers,gain=out)
    with open(ROOT/'results/v4prune.gz','wb') as fp,gzip.GzipFile(fileobj=fp,mode='wb',filename='',mtime=0,compresslevel=5) as z:
        z.write(json.dumps(obj,separators=(',',':')).encode())
    print(dict(powers),flush=True)
if __name__=='__main__':run(d.read())
def new_bound():
    import v4continue as cont
    from fractions import Fraction
    d.data_for(d.read())
    d.use_faces(True,False)
    ds=defaultdict(set)
    for n in (4,5):
        for o,q,h in angles(n):ds[n,h].add(tuple(1+len(drop) for i,drop in q))
    poles=defaultdict(Counter)
    for i in range(6):
        with open(ROOT/f'build/v4cells{i}') as f:
            for line in open(ROOT/f'build/v4fan{i}'):
                name,w,dim,num,*_=line.split()
                n,h,t,j=parse(name);g=group(name);dim=int(dim);num=int(num)
                R=np.array([next(f).split()[2:] for k in range(num)],dtype=np.int64)
                V,I=np.unique(R.reshape(-1,dim),axis=0,return_inverse=True)
                I=I.reshape(num,dim)
                B=slope(name,V)
                A=np.minimum.reduce([d.pol.intercept(name,V,q) for q in ds[n,h]])
                A+=np.array([d.gain_table[name].get(tuple(v),0) for v in V],dtype=np.int64)
                assert np.all((B>0)|(A>0))
                possible={Fraction(k,int(b)) for a,b in zip(A,B) if b for k in range(1,1-int(a))}
                for p in possible:
                    z=B*p.numerator
                    active=(z%p.denominator==0)&(A+z//p.denominator<=0)
                    poles[g][p]=max(poles[g][p],int(active[I].sum(axis=1).max()))
    report={}
    cont.ctx.prec=1024;cont.ctx.cap=12
    e=cont.A([0,1])
    orig=cont.bounds
    try:
        for g,v in poles.items():
            bound={F(str(k)):m for k,m in sorted(v.items())}
            assert all(orig(g)[k]>=m for k,m in bound.items())
            cont.bounds=lambda name:bound
            r=1/cont.unmask(g,e)
            amp=[float(abs(r[i]).log()/cont.arb(10).log()) for i in range(bound[F(1)]+1+int(g!='RR'))]
            report[g]=dict(bound={str(k):m for k,m in bound.items()},degree=sum(v.values()),log10_inverse=amp)
            print(g,len(v),sum(v.values()),max(v),v[1],amp,flush=True)
    finally:cont.bounds=orig
    (ROOT/'results/v4smallmask.json').write_text(json.dumps(report,indent=1)+'\n')
if __name__=='__main__':new_bound()
def joint(intersection=False):
    """A potential product pole must come from one fixed term AND one fixed pair.
    Count templates which could contribute at a specified physical Laurent order.
    """
    arc=d.read();sup={g:supports(q) for g,q in arc.items()}
    d.data_for(arc);del arc
    d.use_faces(True,False)
    ds=defaultdict(set)
    for n in (4,5):
        for o,q,h in angles(n):ds[n,h].add(tuple(1+len(drop) for i,drop in q))
    stats=defaultdict(Counter);per=defaultdict(Counter)
    def bits(q):return int.from_bytes(np.packbits(q).tobytes(),'big')
    for i in range(6):
        with open(ROOT/f'build/v4cells{i}') as f:
            for line in open(ROOT/f'build/v4fan{i}'):
                name,w,dim,num,*_=line.split()
                n,h,t,j=parse(name);g=group(name);dim=int(dim);num=int(num)
                R=np.array([next(f).split()[2:] for k in range(num)],dtype=np.int64)
                if g=='UV':continue
                V,I=np.unique(R.reshape(-1,dim),axis=0,return_inverse=True)
                I=I.reshape(num,dim)
                A=np.minimum.reduce([d.pol.intercept(name,V,q) for q in ds[n,h]])+slope(name,V)
                gain=np.array([d.gain_table[name].get(tuple(v),0) for v in V],dtype=np.int64)
                potential=A+gain<=0
                shift=1 if t else -1
                active=Counter(tuple(sorted(int(a) for a in cell if potential[a])) for cell in I[(potential[I].sum(axis=1)+shift)>=4])
                if not active:continue
                tag=g+''.join(map(str,t))
                T,P,Z,cover=orders(name,V,sup[tag],True)
                nonzero=bits(~Z);allbits=bits(np.ones(len(Z),dtype=bool))
                @lru_cache(None)
                def possible(ray,c):return bits(A[ray]+2*(T[:,ray]+c)<=0)
                @lru_cache(None)
                def ok(sub,needzero):
                    for pair,row in enumerate(P):
                        if intersection:
                            visited=0
                            for ray in sub:visited|=int(cover[pair,ray])
                            if visited==(1<<n)-1:continue
                        avail=nonzero if needzero else allbits
                        for ray in sub:
                            avail&=possible(ray,int(row[ray]))
                            if not avail:break
                        if avail:return True
                    return False
                for cell,count in active.items():
                    for k in range(4,len(cell)+shift+1):
                        stats[g][k,'pre']+=count
                        a=k-shift
                        if any(ok(c,True) for c in combinations(cell,a)) or any(ok(c,False) for c in combinations(cell,a+1)):
                            stats[g][k,'post']+=count
                            per[tag][k]+=count
                ok.cache_clear();possible.cache_clear()
        print(i,dict(stats),flush=True)
    obj=dict(intersection=intersection,note='Rigorous upper counts only. One term, one pair, possible gamma and Pochhammer zeros. Includes phase normalization. Counting simplex templates, not angle orders or physical residues.',counts={g:{str(i):[q[i,'pre'],q[i,'post']] for i in range(4,max(x[0] for x in q)+1)} for g,q in stats.items()},topology=per)
    (ROOT/('results/v4meet.json' if intersection else 'results/v4joint.json')).write_text(json.dumps(obj,indent=1)+'\n')
