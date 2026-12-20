"""Audit both Mellin supports, projected source budgets, and restored per-ray tables."""
from v20rfseven_guard import install
if __name__=='__main__':install(900)
from v20backm67all import *
from v20backm67sum import sets,read_part
from v20mfan import info
from v16geom import supp
from flint import fmpz_mat
from hashlib import sha256
def file(name):return json.loads((results/name).read_text(encoding='utf8'))
def check():
    raw=json.loads(gzip.decompress((results/'v20backfan_raw_RV.json.gz').read_bytes()))
    fan=file('v20backfan_RV.json')
    L=read_part('audit')['rows']
    tables=sets()
    counts=Counter();aux=Counter();build=Counter();dim=Counter();sample=Counter()
    fraw={};orig=0
    for i,(e,M,V,w,s,a)in enumerate(raw):
        for k,x in enumerate(w):
            if x>0 and s[k]in (6*x,7*x) and a[k]<=0:
                assert a[k]%x==0
                aux[i,s[k]//x,a[k]//x]+=1
    for (i,j,m,l,e,M,r),g,u in zip(records(),L,iterate(),strict=True):
        if i not in fraw:
            fraw.clear()
            f,V=mfamily('RV',i)
            B0,sl0,ww=info('RV',V,e,M,f.P)
            fraw[i]=(f,V)
        f,V=fraw[i]
        assert (i,j,m,l)==tuple(g[:4])==u[:4]
        assert V[j,0]==0 and V[j,1]==m-8 and sl0[j]==-m*V[j,1]
        # For each principal ray check exact rank of all differences of exposed supports.
        diff=[]
        for p,b0 in zip(f.P,B0[j]):
            active=[v for v in supp(p)if sum(x*y for x,y in zip(v,r))==b0]
            diff.extend([[x-y for x,y in zip(e,active[0])]for e in active[1:]])
        assert fmpz_mat(diff).rank()==V.shape[1]-1 and gcd(*r)==1
        counts[i,m,l]+=1
        A=initial(f.P,r)
        assert fn(A)==g[5]
        d,w,X,sgn,Y=tables[i,j]
        assert w==2 and X.shape[0]==3*(f.n-1-d)
        dim[m,d]+=1
        if not u[-1]:continue
        b0,Mat,cost,order=tests(f,V,[(1,[j])],source(f))
        rows=u[-1]
        U=np.stack([cost(h)for c,k,h,v,w,q in rows])+b0
        U+=np.array([(*v,w)for c,k,h,v,w,q in rows])@Mat.T
        assert np.all(U[:,0]==U[:,1])and np.min(U)>=l*(-r[1])and not np.any(U>0)
        hi=np.array([k+sum(h) for c,k,h,v,w,q in rows])-U[:,0]
        build.update(map(int,hi))
        sample[m]+=len(rows);orig+=len(rows)
        cost.cache_clear()
    assert counts==aux
    assert len(tables)==len(L)==295 and orig==312090 and max(build)<100
    assert {tuple(z[:2]):z[2]for z in fan['rays']if z[0]in(6,7)and z[1]<=0}==dict(Counter((m,l)for i,j,m,l,*h in L))
    assert all(z[2]==1 for z in fan['orders']if z[0]in(6,7)and z[1]<=0)
    X=read_part('periods_0_1016')
    assert X['complete']and X['summary']['zero']==0
    chosen=Counter()
    for i,j,m,l,t,p in X['rows']:
        assert all(n==0 for n,k in p)
        if p:chosen[m,l]+=1
    doc=read_part('all')
    assert all(q=='0'for m,c,p,q in doc['totals'])
    assert doc['sha256']==sha256((results/doc['source']).read_bytes()).hexdigest()
    assert all(a>0 for v,a,count in read_part('subcheck')['zero_slope_orders'])
    summary=dict(verified=len(L),raw_independent_subset=True,primitive_rank=True,source_terms=sample,degree_bound=build,
                 residual_dimensions=[[*k,w]for k,w in sorted(dim.items())],nonzero_source=[[*k,w]for k,w in sorted(chosen.items())],
                 upper_order=X['highest'],zeros=len(doc['totals']))
    save('_verify',summary)
    print(summary,flush=True)
if __name__=='__main__':check()
