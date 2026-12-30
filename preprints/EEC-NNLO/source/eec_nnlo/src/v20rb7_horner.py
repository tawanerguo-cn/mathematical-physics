"""Simultaneous Euler contiguous shifts via differential powers."""
from v20rb7_equal import *

def fast_shift(h,F,Z,amin,smax):
    d=F.A.nrows()
    qmax=smax-amin-min(k[1]for k in Z)
    @lru_cache(None)
    def factor(a,b):
        den=h+b
        if a>amin:return factor(a-1,b+1)*AP([h+a-1,-1])*(1/den)
        if a+b<smax:return factor(a,b+1)*AP([2*h+a+b,-1])*(1/den)
        return AP([1])
    # Convert external polynomials in L to rows for theta^k F.
    # Multiplication by the k-th derivative then comes last.
    groups=defaultdict(lambda:defaultdict(dict))
    for (a,b,c,s,key,i),p in Z.items():
        groups[i][c,s,key][a,b]=p
    out=defaultdict(lambda:AP([]))
    K=F.A+F.B;M=-F.B
    x=AP([0,-1,1])
    for i,records in groups.items():
        shifts=sorted({k for rows in records.values()for k in rows})
        pos={k:n for n,k in enumerate(shifts)}
        W=Mat(qmax+1,len(shifts))
        for m,ab in enumerate(shifts):
            for j,v in enumerate(factor(*ab).coeffs()):W[j,m]=v
        coeffs={}
        for key,rows in records.items():
            pmax=max(p.degree()for p in rows.values())
            X=Mat(len(shifts),pmax+1)
            for ab,p in rows.items():
                r=pos[ab]
                for j,v in enumerate(p.coeffs()):X[r,j]=v
            coeffs[key]=[AP(row)for row in (W*X).tolist()]
        row={i:AP([1])}
        for k in range(qmax+1):
            for key,parts in coeffs.items():
                for j,v in row.items():out[(*key,j)]+=parts[k]*v
            if k==qmax:break
            nxt=defaultdict(lambda:AP([]))
            for j,p in row.items():
                nxt[j]+=p.derivative()*x
                for m in range(d):
                    if not M[j,m].is_zero() or not K[j,m].is_zero():
                        nxt[m]+=p*AP([M[j,m],K[j,m]])
            row=nxt
    return out

