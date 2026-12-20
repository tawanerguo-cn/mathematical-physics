"""Coefficient identities, independent NLO data and interior GPL checks."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20backuv import *
import v20vseries_uv as small
from flint import fmpq_series as S,ctx
from math import comb

def source(name):
    return {str(float(k)):v for k,v in json.loads((ROOT/'results'/f'{name}.json').read_text(encoding='utf8'))['points'].items()}
def nums(d):return np.array([[mp.mpf(str(q))for q in row]for row in d],dtype=object)
def error(a,b):
    assert a.shape==b.shape
    return dict(absolute=float(max(abs(a-b).flat)),scaled=float(max((abs(a-b)/(1+abs(b))).flat)))
def singular_support():
    # Verify the discriminant as a polynomial identity at > deg_z resultant points.
    from flint import fmpz_mat
    import v20vseries_uvsource as s
    from v20four_hermite import poly
    from math import prod
    states,A,order=s.connection()
    letters={p for row in A for _,p,_ in row}
    roots=set(s.raw()['rational_polys'])|set(s.raw()['connection_polys'])
    assert len(roots)==10 and {p for p in letters if 'k' in p}<=roots
    h=P([0,1])
    for p in letters|roots:
        u=s.polys(s.parse(p).num.terms())
        low=min(j for t in u for j,x in enumerate(t.coeffs())if x)
        high=max(t.degree()for t in u)
        assert high<=2
        for v in (low,high):
            g=P([q[v]for q in u])
            for f in (h,h-1):
                while not g%f:g//=f
            assert len(g)==1,(p,g)
    t=[s.parse(p).num for p in sorted(roots)]
    deg=sum(int(p.degrees()[2]) for p in t)
    count=max(33*deg,236+deg)+1
    for z in range(3,count+3):
        d=prod(poly(p,z)for p in t)
        assert d.degree()==17 and d.denom()==1
        a,b=([int(q)for q in r.coeffs()]for r in (d,d.derivative()))
        mat=fmpz_mat([[0]*j+p+[0]*(33-j-len(p))for p in (a,b)for j in range(34-len(p))])
        disc=-2**18*(3*z-4)**6*(3*z+1)**6*(z*z-z-1)**8*(z-2)**12*(z+1)**12*z**84*(z-1)**100
        assert mat.det()==a[-1]*disc
    return dict(states=len(states),links=sum(map(len,A)),polynomials=len(roots),resultant_samples=count)
def undo_w(n,raw):
    from collections import defaultdict
    cap=ctx.cap
    try:
        ctx.cap=n+4
        y=S([0,1])
        w=(y/(1-y+y*y)).reversion()
        d=1-w+w*w
        Z=defaultdict(P)
        for (b,c,k,j),p in table(n,raw,'w').items():
            t=S(p.coeffs())(w)/d
            for l in range(k+1):
                Z[b,c,k-l,j]+=P(t.coeffs()).truncate(n+2)*comb(k,l)
                t*=d.log()
        assert {k:v for k,v in Z.items()if v}==table(n,raw)
    finally:ctx.cap=cap
def coeffs(n):
    for flag in (False,True):undo_w(n,flag)
    T=table(n,tree=True)
    # Independent measured three-leg pole, from the LO spectrum in z=1-y.
    y=P([0,1]);z=1-y
    series=P([comb(k+4,4)for k in range(n+2)])
    A=((3*z*(3-2*z)*(2-3*z)*series/2).truncate(n+2),
       ((3-2*z)*(2*z*z-6*z+3)*series).truncate(n+2))
    for i,b,c in [(0,-2,2),(1,-2,1),(2,-1,Q(2,3))]:
        assert all(T[b,RAW[i],k,0]==q*c for k,q in enumerate(A))
        assert all(k<2 and j==0 for p,m,k,j in T if p==b and m==RAW[i])
    assert all(c not in RAW[2:] or b>=(-1 if c==RAW[2]else 0) for b,c,k,j in T)
    U=table(n)
    assert not any(b==-4 for b,c,k,j in U)
    assert all(k<=b+4 for b,c,k,j in U)
    assert not coefficient(-1,-4).any()
    assert not coefficient(n,0,'FFF').any()
    assert not coefficient(n,0,'S').any()
    assert tuple(BASIS[:6])==('1','zeta2','zeta3','zeta2^2','zeta5','zeta2*zeta3')
    return dict(tree_rows=len(T),uv_rows=len(U),uv_constants=[BASIS[j]for j in sorted({j for a,b,c,j in U})],
                leading_pole_checks=6*(n+2))
def basic(n):
    refs=source('v4b_match')
    gpl=source('v20four_uv')
    alt={}
    with mp.workdps(75):
        for z in ('0.99','0.95','0.9','0.75','0.5'):
            raw=nums(gpl[z]['raw'][:4])
            uref=nums(gpl[z]['UV'])
            v=nums(refs[z]['tree4'])*[1,-1,1]
            ex=-2*mp.mpf(refs[z]['exchange_CF_CAminus2CF'])
            a=tree(z,n,60)
            h=np.array([a[0]+a[3],a[1]-a[3]/2,a[2]],dtype=object)
            ab=evaluate(z,n,60)
            phys=h[:,:3]
            assert np.max(abs(ab[1:,:6].T-np.array([np.zeros(4,dtype=object),11*h[0]/3,11*h[1]/3,
                -4*h[0]/3,(11*h[2]-4*h[1])/3,-4*h[2]/3],dtype=object)))<mp.mpf('1e-51')
            trial={str(k):error(tree(z,k,60),raw)for k in (4,8,12,17,n)if k<=n}
            forward=small.weighted(z,32,tree=True,digits=60)
            mapped=tree(z,n,60,'w')
            accelerated=weighted(z,n,tree=True,digits=60)
            uaccelerated=weighted(z,n,digits=60)
            t=alt[z]=dict(full_T4_vs_GPL=trial,UV_vs_GPL=error(ab[1:,:6].T,uref),physical_vs_NLO=error(phys,v),
                E0_b0_abs=float(abs(a[3,2]-ex)),vs_forward_x6=error(a,forward),
                mapped_vs_forward_x6=error(mapped,forward),mapped_vs_GPL=error(mapped,raw),
                weighted_vs_GPL=error(accelerated,raw),weighted_vs_forward_x6=error(accelerated,forward),
                weighted_UV_vs_GPL=error(uaccelerated[1:,:6].T,uref),
                UV=[[mp.nstr(v,40)for v in row]for row in ab])
            print(z,trial[str(n)]['absolute'],t['physical_vs_NLO']['absolute'],t['vs_forward_x6']['absolute'],flush=True)
            if float(z)>=.9 and n>=17:
                assert trial[str(n)]['absolute']<4.e-9
                assert t['physical_vs_NLO']['absolute']<4.e-11
            if n>=32:
                assert t['weighted_vs_GPL']['absolute']<1.e-8
                assert t['weighted_UV_vs_GPL']['absolute']<5.e-8
    return alt
def regenerate():
    # Recompute low coefficients using full uncompressed letter series.
    import v20backuv_source as src
    import v20backuv_int as integ
    part={}
    for c,m in (('B',1),('H',1),('L',3)):
        v=src.output(c,m,compact=False)
        part[c]=v
    Y=table(1,tree=True)
    for n in (-1,0,1):
        a=integ.coefficient(n,lambda c,n:part[c].get(n,{}))
        for i,b,k in a:
            for t,j in a[i,b,k].items():
                assert Q(str(j))==Y[b,RAW[i],k,BASIS.index(FULL_BASIS[t])][n+1]
        assert sum(len(q)for q in a.values())==sum(bool(p[n+1])for p in Y.values())
        u=2*n+1
        integ.diag_odd(u,src.L['L']*src.D['L']**(u-src.MIN['L']),part['L'][u])
    return [-1,0,1]
def run():
    n=cached()[0]
    data=dict(scope='Open y=1-z series. GPL transport, opposite series and NLO checks have different dependencies.',
        nmax=n,coefficients=coeffs(n),points=basic(n),direct_recomputed=regenerate(),
        inverse_w_checked=['T4','UV'],singular_support=singular_support())
    (ROOT/'results/v20backuv_checks.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':run()
