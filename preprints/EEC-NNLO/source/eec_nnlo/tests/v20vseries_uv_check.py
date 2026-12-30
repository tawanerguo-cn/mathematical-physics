"""Exact polynomial identities, original GPL comparisons and independent NLO data."""
from hashlib import sha256
import json
import numpy as np
from flint import fmpq_poly as P,ctx,arb
from mpmath import mp
import v20vseries as s
import v20vseries_uv as u
import v20vseries_uvsource as src
from v20vseries_uv_domain import report as domain
RES=s.RES

def read(name):return json.loads((RES/(name+'.json')).read_text(encoding='utf8'))
def table(name):return {float(z):a for z,a in read(name)['points'].items()}
def nums(rows):return np.array([[mp.mpf(str(w))for w in row]for row in rows],dtype=object)
def error(a,b):
    assert a.shape==b.shape
    return dict(absolute=float(max(abs(a-b).flat)),scaled=float(max((abs(a-b)/(1+abs(b))).flat)))
def physical(a):return np.array([a[0]+a[3],a[1]-a[3]/2,a[2]],dtype=object)
def fmt(a):return [[mp.nstr(w,35)for w in q]for q in a]
def arb_table(name):
    with ctx.workdps(72):
        return np.array([[mp.mpf(arb(w).mid())for w in row]for row in read(name)['raw'][:4]],dtype=object)
def nonzero(d):return {k:p for k,p in d.items()if p}
def report():
    mp.dps=68
    d=domain()
    for side in range(2):
        assert src.output(-1,side)==src.direct(-1,side)
    raw=u.table(32,tree=True)
    N,low=u.cached(RES/'v20vseries_uv8.json.gz')
    assert N==8 and nonzero(low)==nonzero(u.table(N,tree=True))
    x=P([0,1])
    for tree in (False,True):
        rows=u.table(32,'x',tree)
        num={k:p*x**4*(1-x)**8*(1+x)**2 for k,p in rows.items()}
        assert nonzero(s.convert(num,32,'z'))==nonzero(u.table(32,'z',tree))
    bz=u.evaluate('.5',32,'x',55)
    for b in s.POWERS:
        r=u.sum_row('.5',b,32,'x',55)
        seq=list(u.iterate('.5',b,32,'x',55))
        assert [i for i,v in seq]==list(range(-1,33))
        assert max(abs(sum(v for i,v in seq)-r))<mp.mpf('1e-59') and np.array_equal(bz[b+4],r)
    assert not any(u.coefficient(-1,0,'S').flat) and not any(u.coefficient(20,-4).flat)
    out=dict(scope='Born, b=-epsilon. Raw B4 and UV. x=z/(1+sqrt(1-z))^2, x6 reexpands (1-x)^6 times spectrum and divides back. Deviations are comparisons at finite truncation, not error bounds.',
             domain=d,nmax=32,raw_rows=len(raw),UV_rows=len(u.table()),raw_basis=u.BASIS,raw_colors=u.RAW,
             UV_colors=u.COLORS,UV_powers=s.POWERS,
             checks=['grouped==direct at n=-1, both k halves','first 10 coefficients vs n<=8 archive','inverse x to z, both raw and UV, every rational coefficient','sum_row, iterate vs evaluate at z=0.5, all b powers'],
             sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (u.SRC,u.CACHE,RES/'v20vseries_uv8.json.gz')},points={})
    nlo=table('v4b_match')
    gpl=table('v20four_uv')
    old=table('v4b_uv')
    for z,t in gpl.items():
        g=nums(t['raw'][:4])
        uv=nums(t['UV'])
        ref=nums(nlo[z]['tree4'])*[1,-1,1]
        E=-2*mp.mpf(nlo[z]['exchange_CF_CAminus2CF'])
        data={}
        for coord in ('z','x','x6'):
            if coord=='x6':
                a=u.weighted(z,32,tree=True,digits=55)
                b=u.weighted(z,32,digits=55)
            else:
                a=u.tree(z,32,coord,55)
                b=u.evaluate(z,32,coord,55)
            h=physical(a)
            r=dict(raw_vs_GPL=error(a,g),UV_vs_GPL=error(b[1:,:6].T,uv),physical_vs_NLO=error(h[:,:3],ref),
                   E0_b0_vs_NLO_scaled=float(abs(a[3,2]-E)/(1+abs(E))),
                   physical_b1_vs_v4b=error(h[:,3],-nums(old[z]['tree4'])[:,3]))
            if z==.5:
                r.update(raw_vs_92=error(a,arb_table('v20four_transport_92')),
                     raw_vs_direct_2D=error(a,arb_table('v20four_uv_9_28_162_1')))
            data[coord]=r
            if coord=='x':
                data['x_raw']=fmt(a)
                data['x_UV']=fmt(b)
        data['old_GPL_NLO_scaled']=t['vs_nlo_scaled']
        if z<=.25:assert data['x']['physical_vs_NLO']['scaled']<1e-32
        if z==.5:
            assert data['x']['UV_vs_GPL']['scaled']<1e-21
            assert data['x']['raw_vs_direct_2D']['absolute']<1e-9
        assert data['x6']['physical_vs_NLO']['scaled']<1e-4
        out['points'][str(z)]=data
        print(z,*[data[c]['physical_vs_NLO']['scaled']for c in ('z','x','x6')],flush=True)
    return out
if __name__=='__main__':
    (RES/'v20vseries_uv_checks.json').write_text(json.dumps(report(),indent=1,allow_nan=False)+'\n',encoding='utf8')
