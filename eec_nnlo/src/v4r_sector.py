"""Two-axis residual FAf PP sector. Exact angular tensor coefficients."""
from v4r_project import *
from v4r_ab import pair
def residual():
    return [(0,4),(1,3),(1,4),(1,5),(2,3),(2,4)]+[(i,j) for i in (1,4) for j in range(6,16)]
def direction(r,s):
    if s>=6:
        out,d=angles(r,s,twoaxes=True)
    else:
        tab,d=pair(r,s)
        out={(a+i,b+j,k,m-2,t+i+j,i,j,-2):v for (a,b,k,m,t,i,j),v in tab.items()}
    return out,d
@lru_cache(None)
def polar(p,q):
    # Contract (n.n1)^p (n.n2)^q with the generating vector g.
    if p+q==0:return {(0,0,0,0):1}
    if p==0:
        return {(k,j,j-l,m):w for (k,j,l,m),w in polar(q,p).items()}
    ans=defaultdict(int)
    for (k,j,l,m),w in polar(p-1,q).items():
        ans[k,j+1,l+1,m]+=w
        ans[k,j+1,l,m+1]+=w
    if p>1:
        for row,w in polar(p-2,q).items():
            k,j,l,m=row
            ans[k+1,j,l,m]+=(p-1)*w
    if q:
        for (k,j,l,m),w in polar(p-1,q-1).items():
            ans[k+1,j,l,m+1]+=q*w
    return ans
@lru_cache(None)
def tensor(p,q):
    out=defaultdict(lambda:ZERO)
    for r in range(p+1):
        for s in range(q+1):
            mult=F(comb(p,r)*comb(q,s)*(-1)**(r+s),2**(p+q))
            for row,w in polar(r,s).items():
                k,j,l,m=row
                den=prod((Q([3+2*t,-2]) for t in range(k+j)),start=Q([1]))
                v=(Q([mult*w*prod(range(2,2+j))]),den)
                out[row]=add(out[row],v)
    return dict(out)
def coeff(r,s):
    tab,d=direction(r,s)
    rows=defaultdict(lambda:ZERO)
    for (a,b,c,m,t,p,q,g),v in tab.items():
        for (k,j,l,o),f in tensor(p,q).items():
            key=(a,b,c,m,t,g,k,j,l,o)
            rows[key]=add(rows[key],mul(v,f))
    d1=[i for i in (17,13) if i in d]
    d2=[i for i in (18,14) if i in d]
    assert d1 and d2 and len(d1)+len(d2)+sum(d.count(i) for i in [12,20,24,28,29,30])==6
    parents=[d.count(29),d.count(30),len(d1)-1,len(d2)-1]
    return dict(parents=parents,axes=[(1 if i==17 else -1,1 if j==18 else -1) for i in d1 for j in d2],rows=serial(rows))
def run():
    tab={f'{i}_{j}':coeff(i,j) for i,j in residual()}
    write('v4r_sector.json',dict(note='Remaining 26 PP FAf. A^a B^b R^c m^M t^t (1-t)^g, k pairings, j uncontracted, l powers of signed lambda A t/2, o powers of cos(12). Rational in eps ascending. parents denote U,V,Delta1,Delta2 denominator counts.',pairs=tab))
    for k,v in tab.items():print(k,len(v['rows']),v['parents'],v['axes'])
if __name__=='__main__':run()
