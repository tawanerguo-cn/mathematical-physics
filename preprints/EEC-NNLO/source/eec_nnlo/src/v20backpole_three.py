"""Independent three-body source rows for the back-to-back pole calculation."""
from collections import defaultdict,Counter
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
import json,gzip
from flint import fmpq as Q,fmpq_poly as P
from v20backvv_anchor import emit,source
from v20vseries_build import mon
from v20backvv_words import rec,mon as to_v
from v20backvv import iterated,den,RES
import v20vv as vv,v20hardpole as hp
WORDS=RES/'v20backpole_words.json.gz'
def correction():
    # K + (2F+2N) P_G + 4F P_D through b^2, before the phase and T3.
    from v20hard_build import sp,HS,SYMBOLS,expand,hard_series
    from v20hardpole_rv import F,N,f,H,A,B,Z,b,hq,hg,S,L,L2,R,colors,kernel
    from v20hardpole_build import fold,reduce,hb
    G=S+b*(L-3*F-R(11,6)*N)+b*b*(L2/2+F*(13-9*Z)+N*(R(67,9)-R(9,2)*Z))
    D=f*(R(2,3)*b-R(23,9)*b*b)
    J=F*(hq+H**2+13-9*Z)+N*(hg+(A*A+B*B-H*H)/2+R(67,9)-9*Z/2)
    shift=sp.Poly((2*F+2*N)*(G-b*b*J)+4*F*(D+b*b*f*R(23,9)),b)
    T=kernel()
    def poly(expr):return sp.Poly(expr,*SYMBOLS,domain=sp.QQ)
    M=[]
    for i in range(3):
        q=sp.Poly(shift.nth(i),F,N,f)
        M.append([poly(t+q.coeff_monomial(c))for t,c in zip(T[i],colors)])
    # The padded rows are discarded. They enable the full hard-series consistency check.
    for i in (3,4):
        M.append([poly(sum(h.diff(x).as_expr()*y for x,y in zip(HS[:2],HS[2*(i-2):])))
                  for h in M[2]])
    inputs={}
    for i,g in enumerate(expand(M,hard_series())[:3]):
        for c,items in fold(g,i).items():
            if items:inputs[i-4,c]=items
    basis,index=hb.basis_for(inputs)
    co={};rows=[]
    for (n,c),items in inputs.items():
        reduced=reduce.summarize_terms(items,index,basis['edges'])
        records=reduce.records(reduced,co)
        rows.append(('local',n,c,records))
    return rows,basis,list(co)
def source_words():
    data=hp._archive()
    basis=vv.archive()['bases']['operator']
    index={tuple(w):i for i,w in enumerate(basis['basis'])}
    old={tuple(x)for x in basis['edges']}
    for rows,B,coeff in [(data['operators'],data['operator'],data['coefficients']),correction()]:
        positions=[index[tuple(w)]for w in B['basis']]
        assert {(positions[i],positions[j],l,q)for i,j,l,q in B['edges']}=={e for e in old if e[0]in positions}
        @lru_cache(None)
        def rat(j):
            e,n,re,im=coeff[j]
            p=mon(*e)/Q(n)
            return P(list(re))*p,P(list(im))*p
        for kind,n,ch,records in rows:
            p=defaultdict(P)
            H=[[(positions[i],k,l,j)for i,k,l,j in row]for row in records]
            for s,rhs in enumerate(source('operator',n,ch,H,rat)):
                emit('operator',s,rhs,p)
            v=defaultdict(P)
            for (w,j,t),p0 in p.items():
                if not p0:continue
                assert not t,(kind,n,ch,w,t)
                assert len(p0)<=41
                for k in (0,1):
                    h=sum((to_v(m)*p0[m]for m in range(k,len(p0),2)if p0[m]),P())/Q(2**(len(w)+10))
                    if not h:continue
                    for u,z in rec(w):v[u,j,k]+=h*z
            for (w,j,k),p0 in v.items():
                if not p0:continue
                assert not any(p0.coeffs()[(1-w.count(2)-w.count(3))%2::2])
                yield [kind,n,ch,w,j,k,list(map(str,p0.coeffs()))]
def save():
    rows=list(source_words())
    names=['v20hardpole_gpl.json.gz','v20vv_gpl.json.gz','amplitude_angle.json']
    z=dict(scope='rr3, rv3, and direct RV before subtracting unweighted tree. Same denominator as v20backvv_words.',
           sha256={n:sha256((RES/n).read_bytes()).hexdigest()for n in names},rows=rows)
    WORDS.write_bytes(gzip.compress(json.dumps(z,separators=(',',':')).encode(),mtime=0))
    print(Counter(t[0]for t in rows),WORDS.stat().st_size,flush=True)
    load.cache_clear()
@lru_cache(None)
def load():
    raw=json.loads(gzip.decompress(WORDS.read_bytes()))
    assert all(sha256((RES/p).read_bytes()).hexdigest()==h for p,h in raw['sha256'].items())
    return [(a,b,c,tuple(w),j,k,P([Q(t)for t in p]))for a,b,c,w,j,k,p in raw['rows']]
def projected(nmax):
    if not isinstance(nmax,int)or nmax< -1:raise ValueError(nmax)
    h=nmax+4;N=2*h
    word=iterated(N);pre=defaultdict(P)
    for a,b,c,w,j,p,k in load():
        for l,f in enumerate(word(w)):pre[a,b,c,l,j,p]+=k.mul_low(f,N+1)
    word.cache_clear()
    D=[den(h,p)for p in (0,1)]
    R=defaultdict(P)
    for (a,b,c,l,j,p),k in pre.items():
        if k:
            assert not any(k.coeffs()[1::2])
            R[a,b,c,l,j]+=P(k.coeffs()[::2]).mul_low(D[p],h+1)
    out=defaultdict(dict)
    for (a,b,c,l,j),k in R.items():
        if not k:continue
        assert not k.truncate(3)
        out[a][b,c,l,j]=k.right_shift(3)/Q(2**l)
    return dict(out)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
    save()
    print({t:len(r)for t,r in projected(32).items()})

