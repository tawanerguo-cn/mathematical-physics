"""Direct projection of the angular Taylor series to the (02,12) sector.

Higher N does not require expanding all four-body families. Both D variables
must remain to power -1. The only retained coefficient of their Taylor
multiplier is therefore the constant term in each of them.
"""
from collections import defaultdict,Counter
from functools import lru_cache
from v20rfour import base_rows,b,one4,zero4,X4,B4,mass,newton_data,rvalues,degree,choose
from v20input import results
from v20rfseven_rows import manifest,read
from math import comb

def constant(P):return P.subs({'e':0,'z':0})

@lru_cache(None)
def common(order):
    powers=[(1+order+3*b,constant(P))for P in B4]+[(-5-order-8*b,constant(mass(15)))]
    values=[one4]
    derivative=[(-1)**(k-1)*sum((c*P**k for c,P in powers),zero4)for k in range(1,order+1)]
    for j in range(1,order+1):
        values.append(sum((values[j-i]*derivative[i-1]for i in range(1,j+1)),zero4)/j)
    return values

@lru_cache(None)
def multiplier(order,m,J):
    out=[]
    def gen(n,L,idx,fac):
        if idx==len(masks):
            out.append((tuple(sorted(L)),fac*common(order)[n]))
            return
        a,k=masks[idx]
        P=constant(mass(a))
        for j in range((n if P else 0)+1):
            gen(n-j,L+(a,)*j,idx+1,fac*((-1)**j*comb(k+j-1,j))*P**j)
    masks=sorted(Counter(J).items())
    gen(m,J,0,one4)
    return tuple(out)

def expanded(order):
    tables=defaultdict(lambda:defaultdict(lambda:zero4))
    for j,I,J,rows in base_rows(3-order):
        if I not in ((7,15),(7,15,15)):continue
        P=[r for r in rows if r[3][0]<0 and r[3][2]<0]
        if not P:continue
        assert all(r[3][0]==r[3][2]==-1 for r in P)
        for c,x in newton_data(P).items():
            for K,F in multiplier(order,order+j-3,J):
                tables[I,K][c]+=x*F
    for idx,(I,J)in enumerate(sorted(tables)):
        out=defaultdict(list)
        for c,j,X,D,n,d in rvalues(tables.pop((I,J))):
            assert order<=-degree(I,J,X)<=2*order
            p=tuple(i for i,v in enumerate(D)if v<0)
            assert p in ((0,2),(0,1,2),(0,2,3))
            out[c,p].append([j,X,D,n,d,0])
        for (c,p),L in out.items():yield (idx,I,J,p,c),L

def source(order):
    if order<0:raise ValueError(order)
    archive=results.parent/'build'/f'v20rfseven_{order}'/'manifest.json'
    if order not in (0,1):
        yield from expanded(order)
        return
    if not archive.is_file():
        from v20rfour import group_rows,series
        for idx,(I,J,P)in enumerate(group_rows(1) if order else series()):
            I,J=tuple(I),tuple(J)
            if I not in ((7,15),(7,15,15)):continue
            S=defaultdict(list)
            for c,j,X,D,a,d in P:
                p=tuple(i for i,t in enumerate(D)if t<0)
                if 0 in p and 2 in p:S[c,p].append([j,list(X),list(D),a,d,0])
            for (c,p),L in S.items():yield (idx,I,J,p,c),L
        return
    for name,row in manifest(order)['groups'].items():
        if not row['cycle']:continue
        p=tuple(row['p'])
        assert p in ((0,2),(0,1,2),(0,2,3))
        for idx,I,J,c,rows in read(name,order):
            yield (idx,I,J,p,c),rows

