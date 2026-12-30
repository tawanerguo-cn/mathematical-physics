"""Physical normalization, source replacement and exact support tests."""
from v20rfseven_sum import table,expected,collect
from v20rfseven_run import stored,expected as old
from v20rfseven_mix import divisor
from v20rfamix_base import denominator
from v20rfseven_rows import Q,manifest,Counter
from v20rfseven_leaf import beta_shift
from v20rfseven_residue import compute
from v20rfseven_raw import ratio
from v20rfseven import gam
import sympy as sy
import sys
def check_high_face():
    from v20rfseven_contact import face,ring,fkey,Mat,Set,Rat,b,one
    d=ring().gens()[4]
    D={fkey(d):Mat([[2]]),fkey(1+d):Mat([[-2]])}
    for n in range(1,6):
        K=Set(D).product([(d,n-1)])[1]
        _,W,H,k=face(D,{K:one},{},{fkey(1+d):-1})
        U=one;V=Rat([])
        for j in range(n):U,V=U*(-2*b-j)/(j+1),(V*(-2*b-j)-b*U)/(j+1)
        assert k==n and all(W[()][i]==U[i] and H[()][i]==V[i]for i in range(8))
    print('integer and logarithmic boundary jets through order 5',flush=True)

def check_anchor():
    v=stored(0)
    assert v
    for r in v.values():
        ref=old(r['name'],r['color'])
        for i,w in ref.items():assert not sy.expand(w-sy.sympify(r['b'].get(str(i),0)))
    for k in (1,2):
        for a in range(-1,8):
            V=ratio(a,k)[0]
            assert all(V[i]==gam(a)[i]for i in range(9))
    for j in range(6):
        for h in range(4):
            w=beta_shift(j,h)
            assert w[0]==0
            assert w[1]==Q(1,(1+j+h)*int(sy.binomial(j+h,h)))
    print('normalization checks',len(v),flush=True)

def check_divisors():
    x,y=sy.symbols('b rho')
    for tag in ('S','J'):
        M,N=divisor(tag)
        L=sum((a+c*y)*x**j for j,(a,c)in enumerate(zip(M,N)))
        P=sy.Poly(L*denominator(tag,x,y)-1,x,y)
        assert all(i>=8 or j>=2 for (i,j),q in P.terms())
    A=compute();H=table('v20rfseven_blocks_S')
    s=table('v20rfseven_residue')
    for c,B in A.items():
        for j,u in B.items():
            assert not sy.expand(u-sy.sympify(s[str(c)][str(j)]))
            v=sum(sy.sympify(t['rho_minus1'].get(str(j),0))for t in H.values()if t['c']==c)
            assert not sy.expand(u-v)
    print('S bubble against Euler and both denominator jets',flush=True)

def check_tally():
    src,ext,r=expected('native')
    assert len(manifest()['groups'])==94
    groups=Counter();cols=Counter()
    for k,n in src.items():cols[int(k.split('.')[-1])]+=n
    for (name,c),n in ext.items():cols[c]+=n;groups[name]+=n
    assert groups=={'v20rfbeam':19957,'v20rfbeam_forest':57905,'v20rfbeam_extra':15993}
    assert cols=={0:69352,1:121258,2:145776,3:16374,4:41568,6:1658}
    print('disjoint totals',sum(cols.values()),flush=True)

def check_decompositions():
    from v20rfseven_prod import Plan,Raw
    from v20rfseven_gauge import Chart,source,trim
    from v20rfbeam_extra_axis import ratio as share
    from v20rfseven import check
    plan=Plan(Raw((2,4),(3,)))
    used=0
    for t,blocks in plan.jet.items():
        for q,k in enumerate(blocks):
            if k:
                assert plan.op(q,t)==k
                used+=1
    assert used==12
    rows=source('e12_j13','direct')[1]
    R=Chart((1,2),(13,))
    diagrams=[]
    for c,X in rows.items():
        D,E,var=R.lean(R.expression(trim(X)))
        D,E=share(D,E,var,1,9)
        D,E=share(D,E,var,0,8)
        assert check(D,E,(9,4,3,8,0,1))=={'rays':15,'bad':[]}
        diagrams.append(D)
    assert len(diagrams)==3 and all(D==diagrams[0]for D in diagrams)
    print('chart derivatives',used,'direct 12/13 common systems',len(diagrams),flush=True)
def check_join(branch):
    Y=collect(branch)
    saved=table('v20rfseven_all')if branch=='native'else table('v20rfseven_mix')[branch]
    for c,V in Y['b'].items():
        for j,v in V.items():
            assert not sy.expand(v-sy.sympify(saved['b'][c][j]))
            assert not sy.expand(v-16*sy.sympify(saved['spectrum_b'][c][j]))
    assert Y['total_records']==sum(Y['counts'].values())==saved['total_records']
    print(branch,Y['total_records'],flush=True)

def check_projection():
    import os
    from v20rfseven_vector import runset
    os.environ.update(V20RFSEVEN_NATIVE='6',V20RFSEVEN_FOLD='1',V20RFSEVEN_PIECE='24000')
    runset(('direct',),('e24_j13',),show=True,compare=True,pack=5,mode='source')
    print('integer and Taylor-lane transport compared with scalar integration',flush=True)

def check_subtotals():
    H=table('v20rfseven_all')
    assert H['colors']=={str(i):label for i,label in enumerate('FFF FFA FAA FFf FAf Fff S'.split())}
    for c in range(7):
        V=table('v20rfseven_color'+str(c))
        assert len(V['b'])==1
        i=next(iter(V['b']))
        assert i==str(c)
        assert H['counts'][i]==V['counts'][i]
        for k,t in V['b'][i].items():
            assert not sy.expand(sy.sympify(t)-sy.sympify(H['b'][i][k]))
    print('seven numeric color subtotals including the empty Fff support',flush=True)

def check_bare():
    from v20rfseven_bare import get,archive,sector
    from collections import defaultdict
    from hashlib import sha256
    def same(total,pieces):
        for k in ('b','rho_minus1'):
            for j in map(str,range(-7,1)):
                exact=sum(sy.sympify(p[k].get(j,0))for p in pieces.values())
                assert sy.expand(exact-sy.sympify(total[k].get(j,0)))==0
    # The stored signatures include FLINT's display of the series cutoff.
    # The independent residue checker requests 16, the production cells 14.
    from flint import ctx
    old=ctx.cap
    try:
        ctx.cap=14
        _,raw=get('native','e24_jnone')
    finally:ctx.cap=old
    pieces=slices=0
    for c in (0,1,2,4):
        bank=archive('bare_'+str(c))
        full=archive('native_bare'+str(c))['e24_jnone.'+str(c)]
        dirs=defaultdict(lambda:defaultdict(dict))
        for k,v in raw[c].items():
            if v and k[-1]<=1:dirs[str(sector(k[3]))][k[3]][k]=v
        assert set(dirs)==set(bank)
        same(full,bank)
        for s,data in dirs.items():
            pieces+=1
            assert bank[s]['terms']==sum(map(len,data.values()))
            q=bank[s]['audit'].get('slices')
            if not q:continue
            subs=archive(q)
            assert len(subs)==min(len(data),int(q.split('_')[-1]))
            lanes=[{}for _ in subs]
            for D,items in sorted(data.items(),key=lambda p:(-len(p[1]),p[0])):
                min(lanes,key=len).update(items)
            for i,x in enumerate(lanes):
                h=sha256(repr(sorted((k,str(v))for k,v in x.items())).encode()).hexdigest()
                assert h==subs[str(i)]['sha256'],(c,s,i)
                slices+=1
            same(bank[s],subs)
    print('independent sums of all no-recoil cells',pieces,'and input hashes of slices',slices,flush=True)

if __name__=='__main__':
    check_anchor()
    check_high_face()
    check_divisors()
    check_tally()
    check_decompositions()
    if '--mix'in sys.argv:
        for k in ('direct','S','J'):check_join(k)
    if '--native'in sys.argv:
        check_join('native')
        check_subtotals()
        check_bare()
    if '--projection'in sys.argv:check_projection()

