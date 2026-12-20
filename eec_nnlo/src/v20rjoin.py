"""Assemble independent angular regions at nonzero b before extracting the finite part."""
from v20rlog import read,source,middle,projections,weights,COLORS,zero,fac,res,sp,json,every_branch
from functools import lru_cache
from collections import defaultdict
import hashlib
def exact(x):
    u=sp.sympify(x)
    if u.atoms(sp.Float):raise ValueError(x)
    return sp.expand(u)
def dp(d):
    return {int(k):exact(v)for k,v in d.items()if int(k)<=0}
def jet(K):
    """K uses epsilon=-b and a/2. Its open spectral coefficient has K/16."""
    return {k:(-1 if k%2 else 1)*v/16 for k,v in dp(K).items()}
def row_sum(*cols):
    return {i:sp.expand(sum((col.get(i,zero)for col in cols),zero))for i in range(-7,1)}
def serial(d):return {str(k):str(v)for k,v in d.items()if v}
def eigendata(n,c):
    """RR_m and RV_m with z^(n+mb) stripped. Never infer a missing input from poles."""
    assert n in (-1,0)
    rr1=dp(read('rthree_match'if n<0 else 'rthree_B1')['RR_A1'if n<0 else 'RR_B1'].get(c,{}))
    rr2=dp(read('rpair')['powers'][str(n+3)][c]['Z'])
    if n<0:
        jt=read('closed')['colors'][c]
        rr3=jet(jt['K3q4_epsilon'])
        low='r00_sum_-1'
    else:
        w=read('rfjoin')
        assert w['records']==1841364 and w['complete']
        rr3=dp(w['spectrum_b'][c])
        low='r00_sum'
    assert read(low)['complete']and read(low)['covered_rays']==965
    def one(k):
        pts=[(i,v)for color,m,l,i,v in read(k)['terms']if n==m and c==color]
        assert len(set(i for i,v in pts))==len(pts)
        assert all(l==0 for color,m,l,i,v in read(k)['terms']if n==m and c==color)
        return dp(dict(pts))
    rv1=one(low)
    rv2=row_sum(one('r01_sum'),one('r10_sum'))
    rv3=one('rmv_11_sum')
    if n<0:
        assert row_sum(rv3)==row_sum(jet(jt['K3q3_epsilon'])),(n,c,rv3)
    return [rr1,rr2,rr3],[rv1,rv2,rv3]

@lru_cache(None)
def rv_joint():
    u=read('rmv_sum')
    assert u['rays']==2418 and len(u['terms'])==158 and len(u['expanded'])==149
    def rows(k):
        d={(c,n,j,i):exact(v)for c,n,j,i,v in u[k]}
        assert len(d)==len(u[k])and all(c in COLORS and n in (-1,0) and -7<=i<=0 for c,n,j,i in d)
        if k=='terms':assert all(j in (1,2,3)for c,n,j,i in d)
        else:assert all(0<=j<=7+i for c,n,j,i in d)
        return d
    return rows('terms'),rows('expanded')
def rv_check(n,c,rv):
    u,v=rv_joint()
    for k in range(-7,1):
        for m in range(1,4):
            assert sp.expand(rv[m-1].get(k,zero)-u.get((c,n,m,k),zero))==0,(c,n,m,k)
        for j in range(8+k):
            s=sum(rv[m-1].get(k-j,zero)*m**j for m in range(1,4))/fac(j)
            assert sp.expand(s-v.get((c,n,j,k),zero))==0,(c,n,j,k)
def single(n,c,p1=None,p3=None):
    """Projection with only m=2 and one of 1,3. Arguments are full RR+RV simple poles."""
    assert (p1 is None) != (p3 is None)
    T=source(n)
    p2=middle(n).get((c,-1),zero)
    h=T[c,-1,0]
    return sp.expand(T[c,0,1]+(-h+p2+2*p3 if p1 is None else -3*h-p2-2*p1))
def test(n,c,direct=True):
    rr,rv=eigendata(n,c)
    rv_check(n,c,rv)
    P=[row_sum(a,b)for a,b in zip(rr,rv)]
    assert all(P[1][k]==middle(n).get((c,k),zero)for k in range(-7,1))
    T=source(n)
    residual={}
    coeff=[]
    for p in range(-7,1):
        for l in range(8+p):
            v=sp.expand(T.get((c,p,l),zero)+sum(P[m-1][p-l]*m**l for m in range(1,4))/fac(l))
            if p or l>2:
                if v:residual[p,l]=v
            else:coeff.append(v)
    if residual:
        if direct:raise ArithmeticError((n,c,residual))
        print('residual',n,c,residual,flush=True)
    lead=read('closed')['colors'][c]['distribution']['small']
    if n<0:
        delta=[sp.expand(u-exact(v))for u,v in zip(coeff,lead,strict=True)]
        if any(delta):
            if direct:raise ArithmeticError((c,delta))
            print('leading delta',c,delta)
    if c=='Fff':
        ref=read('nineflseries')['coefficients'][str(n)]
        assert all(q==exact(ref['log'+str(j)])for j,q in enumerate(coeff))
    if direct:
        h,R,B=projections(n,c)
        assert not R and coeff[2]==h[2]
        assert single(n,c,p1=P[0][-1])==coeff[1]==single(n,c,p3=P[2][-1])
        assert all((P[0][j],P[2][j])==v for j,v in B.items())
    return dict(RR=list(map(serial,rr)),RV=list(map(serial,rv)),bare=list(map(serial,P)),
                log=list(map(str,coeff)),numeric=[str(sp.N(q,32))for q in coeff])
def run(n):
    ans={c:test(n,c)for c in COLORS}
    def weighted(v):
        return [sp.expand(sum(x*y for x,y in zip(w,t)))for t in zip(*v)]
    w=weights
    h=weighted([list(map(exact,ans[c]['log']))for c in COLORS])
    ans['nf5']=dict(log=list(map(str,h)),numeric=[str(sp.N(q,36))for q in h])
    print('n',n,ans['nf5'],flush=True)
    return ans
def save(last=0):
    t={str(n):run(n)for n in range(-1,last+1)}
    names=['closed','rthree_match','rpair','r00_sum_-1','r01_sum','r10_sum','rmv_11_sum','nineflseries','rmv_sum']
    if last==0:names+=['rthree_B1','rfjoin','r00_sum']
    ids={q:hashlib.sha256((res/f'v20{q}.json').read_bytes()).hexdigest()for q in names}
    out=dict(scope='Born dz, mu=Q, a^3. b=-epsilon. log=[1,log z,(log z)^2] coefficients. RR, RV and their sum use m=1,2,3 order.',
             colors=COLORS,weights=list(map(str,weights)),sha256=ids,coefficients=t)
    (res/('v20rjoin'+('_lead'if last==-1 else '')+'.json')).write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    save(-1 if '--lead'in sys.argv else 0)
