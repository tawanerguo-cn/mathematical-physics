"""Exact, independent all-D s34 projections of archived rows, plus format invariants."""
from pathlib import Path
from collections import Counter,defaultdict
from hashlib import sha256
from functools import lru_cache
from itertools import combinations
from math import prod
import json,gzip
import sympy as S
from v4g_spin import spin,factors

ROOT=Path(__file__).resolve().parents[1]
D,x=S.symbols('D x')
def read():
    stats=json.loads((ROOT/'results'/'v4g_stats.json').read_text())
    raw=gzip.open(ROOT/'results'/'v4g_kernel.json.gz','rb').read()
    assert sha256(raw).hexdigest()==stats['sha256_decompressed']
    raw=raw.decode()
    j=raw.index('"rows":[')
    scale=S.Rational(*json.loads(raw[:j]+'"rows":[]}')['multiplier'])
    assert scale==S.Rational(-1,512)
    i=j+8
    decode=json.JSONDecoder().raw_decode
    data=[];N=0;count=Counter()
    while raw[i]!=']':
        if raw[i]==',':i+=1
        (color,e,l,t),i=decode(raw,i)
        assert l[0]==0 and l[-1].bit_count()>1 and all((a&b)==a and a!=b for a,b in zip(l,l[1:]))
        assert all(1<m.bit_count()<4 for m in e) and e==sorted(e)
        assert all(len(term)==14 and sum(term[3:])==len(e)+len(l)-3 and
            2*term[9]+sum(term[10:])<=len(l) for term in t)
        if l[-1]==12:data.append((color,e,l,t))
        N+=len(t);count[color]+=1
    assert N==stats['terms'] and count==stats['by_color']
    return scale,data

def project(scale,records,kin):
    """Cut L^2=(L+p3+p4)^2=0, azimuthal average and beta moment."""
    a,b,c,d,h,f=kin
    gram={(i,j):q for (i,j),q in zip(combinations(range(4),2),kin)}
    def mass(m):
        return sum(v for (i,j),v in gram.items() if (m>>i)&(m>>j)&1)
    bins=defaultdict(Counter)
    for col,e,l,t in records:
        assert col in ('FAf','FAA') and l in ([0,8,12],[0,4,12],[0,12])
        sector='self' if len(e)==6 else 'vertex'
        pref=scale/prod(map(mass,e))
        for p,q,r,*k in t:
            if k[6]:continue
            bins[col,sector,tuple(l)][r,*k[7:]]+=pref*S.Rational(p,q)*prod(v**j for v,j in zip(kin,k))
    # L + p4 has squared mass -f x, and L + p3 correspondingly -f (1-x).
    u=[-x*b-(1-x)*c,-x*d-(1-x)*h]
    b1,b2=[b,d],[c,h]
    def cov(i,j):
        return -2*x*(1-x)*f*((a if i!=j else 0)-(b1[i]*b2[j]+b1[j]*b2[i])/f)/(D-2)
    @lru_cache(None)
    def moment(i,j):
        ids=[0]*i+[1]*j
        assert len(ids)<=3
        return prod(u[z] for z in ids)+sum(cov(ids[r],ids[s])*prod(u[ids[w]] for w in range(len(ids)) if w not in (r,s))
                     for r,s in combinations(range(len(ids)),2))
    def evaluate(items,l):
        expr=sum(q*D**r*moment(i,j)*(-f*(1-x))**m*(-f*x)**n for (r,i,j,m,n),q in items.items())
        poly=S.Poly(S.cancel(expr),x)
        a=(D-2)/2
        dx,dy=-int(8 in l),-int(4 in l)
        return S.factor(sum(z*S.rf(a,k+dx)*S.rf(a,dy)/S.rf(2*a,k+dx+dy)
                       for (k,),z in poly.terms())/((-f) if len(l)==3 else 1))
    res=defaultdict(int)
    for (col,sect,l),items in bins.items():res[col,sect]+=evaluate(items,l)
    tree,Y=spin(kin,D)
    FAA,FAf=factors(kin,D)
    # Only the sum of triangle and bubble satisfies the p4 Ward identity.
    # Ratios of the bubbles cancel the common (gauge-dependent) tree contraction.
    ratios={'closed_over_W':S.factor((res['FAf','vertex']+res['FAf','self'])/tree),
            'g_plus_ghost_over_fermion':S.factor(res['FAA','self']/res['FAf','self'])}
    TV=S.factor(-res['FAf','self']*(D-1)/(2*(D-2)))
    assert S.cancel(TV-tree-Y)==0
    assert S.cancel(res['FAf','vertex']+res['FAf','self']-FAf)==0
    ratios['full_g_plus_ghost_over_projection']=S.factor((res['FAA','self']+res['FAA','vertex'])/FAA)
    assert ratios['full_g_plus_ghost_over_projection']==1
    print('scale',S.factor(tree),'ratios',ratios,flush=True)
    assert S.cancel(ratios['closed_over_W']-2*(D-4)/((D-1)*(D-2)))==0
    assert S.cancel(ratios['g_plus_ghost_over_fermion']+(3*D-2)/(4*(D-2)))==0
    return dict(tree=str(S.factor(tree)),TV=str(TV),ratios={name:str(v) for name,v in ratios.items()})

def main():
    scale,records=read()
    report=[]
    for point in [(8,5,6,4,9,7),(2,3,5,7,11,13),(1,1,1,1,1,1)]:
        kin=tuple(S.Rational(v,sum(point)) for v in point)
        report.append(dict(s_unnormalized=point,**project(scale,records,kin)))
    (ROOT/'results'/'v4g_exact.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':main()
