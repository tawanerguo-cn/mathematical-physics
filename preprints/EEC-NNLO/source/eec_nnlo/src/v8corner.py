"""Exact soft-collinear corner of the RR kernel, no spin averaging and all epsilon orders."""
from v8ideal import *
from itertools import permutations
from v4moments import D
import v4b_tree as four
K=four.C;Z=K.constant(0)
def bit(m,i):return (m>>i)&1
def dictionary(n,p):
    y=K.gens()
    return [Z if p[i]<0 or p[j]<0 else y[four.pairs.index(tuple(sorted((p[i],p[j]))))] for i,j in combinations(range(n),2)]
def remask(m,p):return sum(1<<k for i,k in enumerate(p) if k>=0 and bit(m,i))
def den(m):return sum(y for (i,j),y in zip(four.pairs,K.gens()) if bit(m,i) and bit(m,j))
def five():
    # -1 soft gluon, canonical hard parent 2, other spectator 3 and detectors 0,1.
    rows=defaultdict(lambda:Z)
    for src in ('RRs','RRi','RRq','RRg'):
        raw=defaultdict(lambda:C.constant(0))
        for c,w,E,N in rrblocks(src):
            if sum(m.bit_count()==2 for m in E)<2:continue
            for k,b in enumerate(w.coeffs()):
                if b:raw[c,k,tuple(sorted(E))]+=N*b
        for p in permutations((-1,0,1,2,3)):
            i,j=p.index(-1),p.index(2);mask=(1<<i)|(1<<j)
            arg=dictionary(5,p)
            for (c,k,E),N in raw.items():
                if not N or E.count(mask)!=1:continue
                assert sum(1 for m in E if bit(m,i) and m.bit_count()==2)<=2
                soft=[m for m in E if bit(m,i) and m.bit_count()==2]
                if len(soft)!=2:continue
                F=tuple(sorted(remask(m,p)+(4 if m in soft else 0) for m in E if m!=mask))
                assert all(m.bit_count()>=2 for m in F)
                rows[c,k,F]+=N.compose(*arg)/12
        log(src,len(rows))
    return rows
def parent():
    rows=defaultdict(lambda:Z)
    for p in permutations(range(4)):
        arg=dictionary(4,p)
        for tag,E,n,N in four.rows():
            adj=tag<=2 and p.index(2)>=2
            basis=[('FFA' if adj else 'FFF',1)] if tag==0 else [('FAA' if adj else 'FFA',1)] if tag<=2 else [('FFf',1)] if tag==3 else [('FFF',1),('FFA',Q(-1,2))]
            F=tuple(sorted(remask(m,p) for m in E))
            u=N.compose(*arg)/4
            for c,f in basis:
                for k,b in enumerate((D**n).coeffs()):
                    if b:rows[c,k,F]+=b*f*u
    return rows
def group(rows):
    out=defaultdict(lambda:defaultdict(lambda:Z))
    for (c,k,F),N in rows.items():
        if not N:continue
        lower=[]
        for m in F:
            f=den(m)
            if not N%f:N=N/f
            else:lower.append(m)
        out[c,k][tuple(lower)]+=N
    return out
def compare():
    a=group(five());b=group(parent())
    reports={}
    for c,k in sorted(a.keys()|b.keys()):
        M=Counter()
        for r in (a[c,k],b[c,k]):
            for E,N in r.items():
                if N:M|=Counter(E)
        def join(z):
            data={E:N for E,N in z.items() if N}
            for m,j in M.items():
                out=defaultdict(lambda:Z)
                for E,N in data.items():out[tuple(k for k in E if k!=m)]+=N*den(m)**(j-E.count(m))
                data=out
            return data.get((),Z)
        left=join(a[c,k]);right=join(b[c,k])
        q=left.leading_coefficient()/right.leading_coefficient() if right else Q(0)
        log(c,k,len(left),len(right),q,left==q*right)
        assert left==q*right
        assert q==(Q(2,3) if right else Q(0)) and bool(right)==(c not in ("FAf","S"))
        reports[c+'_'+str(k)]=[len(left),len(right),str(q)]
    return reports
if __name__=='__main__':
    (root/'results/v8corner.json').write_text(json.dumps(compare(),indent=1)+'\n')
