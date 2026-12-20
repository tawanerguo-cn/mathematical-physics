"""Small, read-only checks of the mass moments and the RR subset ledger."""
import json
from v20master import ctx,R,calculate,root,uv
from v20master_cert import audit
from v20master_rr import read,kind,colors
from v20master_check import test_mixed as mixed_diagnostic

def record(name):
    return json.loads((root/'results'/('v20master'+name+'.json')).read_text(encoding='utf8'))

ctx.cap=4
ctx.dps=80
cert=record('_cert')
assert audit()==cert['support']
a,groups=calculate(N=158,dps=152,certify=True)
for i,row in enumerate(cert['partial_T4']):
    for k,v in enumerate(row):
        original=R(v)
        assert original.rad()<R('1e-32')
        assert original.overlaps(a[i][k])
        assert original.overlaps(sum(R(v[i][k]) for v in cert['by_group'].values()))
assert (R(cert['partial_T4'][1][3])*11/3).overlaps(R(cert['partial_UV_FAA_finite']))
assert mixed_diagnostic()['maximum']<1.e-37
assert max(row['checks'][-1]['maximum'] for row in record('_check')['phase_space'])<2.e-9
rr=record('_rr')['results']
T={i:(e,len(t)) for i,e,t in read()}
assert len(T)==58
assert rr['all58']['records']==74921
assert rr['all58']['max_scaled_shift']<1.e-15
assert record('_sum')['scaled_shift']<1.e-18
checks=record('_rr_check')
assert checks['v20cl']['maximum_relative']<1.e-14
assert checks['mass13']['max_relative'][-1]<6.e-6
seen=set()
for k in ('v20cl','mass13','other34'):
    for j,row in rr[k]['groups'].items():
        i=int(j)
        assert i not in seen and kind(T[i][0])==k
        assert T[i]==(tuple(row['masks']),row['records'])
        seen.add(i)
assert seen==set(T)
for c,D in rr['all58']['values'].items():
    for m,L in D.items():
        for j,v in enumerate(L):
            subtotal=sum(R(row['values'][c][m][j]) for k in ('v20cl','mass13','other34')
                         for row in rr[k]['groups'].values() if c in row['values'])
            assert abs(R(v)-subtotal)<R('1e-19')*(1+abs(R(v)))
anti=record('_anti')
assert len(anti['values'])==10 and anti['independent_relative_b043']<1.e-15
other=record('_68')
assert other['M1_checks_b043'][-1]['M1_relative']<1.e-14
for t in (anti,other):
    assert T[t['id']]==(tuple(t['masks']),t['records'])
    assert t['scaled_shift']<1.e-12
    assert kind(t['masks'])=='mass13'
for k in range(7):
    c=other['values']['0.5']
    assert abs(R(c['FFF'][k])-2*R(c['FAA'][k]))<R('1e-19')
    assert abs(R(c['FFA'][k])+3*R(c['FAA'][k]))<R('1e-19')
one=record('_one')
assert one['scaled_shift']<1.e-15 and one['M1_checks_b043'][-1]['M1_relative']<1.e-14
assert one['ids']==[193,451] and one['records']==2309
for i,e in zip(one['ids'],one['masks']):
    assert T[i][0]==tuple(e) and kind(e)=='mass13'
for c,L in one['values']['0.5'].items():
    for k,x in enumerate(L):
        y=sum(R(row['0.5'][c][k])for row in one['shapes'].values() if c in row['0.5'])
        assert abs(R(x)-y)<R('1e-19')
general=record('_general')
trace=record('_trace')
target={i for i,(e,n) in T.items() if kind(e)=='mass13'}
assert {r['id'] for r in general['rows']}=={r['id'] for r in trace['rows']}==target
assert sum(r['count'] for r in trace['rows'])==18077
assert {r['id'] for r in general['rows'] if len(r['branch_shifts'])>1}=={253,257,281}
assert max(r['errors'][-1] for r in general['rows'])<1.3e-10
assert max(u for r in trace['rows'] for u in r['relative'].values())<1.e-8
from v20master_general import example
for j in (253,281,439,602):
    kernel=example(T[j][0],general['h'])
    series=kernel.coefficients(6)
    x=general['x']
    val=sum(a*x**(s+i) for s,row in series.items()for i,a in enumerate(row))
    assert abs(val/kernel.direct(x,9)-1)<5.e-6
print('UV 17 groups, mixed angles, RR 58 moments, four angular results and 13 inner expansions passed.')
