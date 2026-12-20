"""v7 checks that use only archived inputs, including a fresh IBP reduction and Li2 evaluation."""
from v7reduce import *
from v7jac import cert
from v7third import proof,interior
from v7li import expand,closed
from v7verify import free,kz
from v7rvreduce import rows
from v7join import evaluate,read
from v4moments import rrblocks
import math
mp.dps=59
assert len(free())==4
kz()
for n,total,size in ((4,2544,8),(5,148650,22)):
    data=read('v7energy%d'%n);shp=Fibre((0,1),*sample(n))
    assert data['blocks_including_pairs']==total and data['size_union']==size
    blocks=defaultdict(lambda:defaultdict(P))
    for src in (['UV'] if n==4 else ['RRq','RRs','RRi','RRg']):
        obj=json.load(gzip.open(root/('results/v7energy_'+src+'.json.gz')))
        for pair,t in obj['pairs'].items():
            for c,raw in t.items():add(blocks[c],decode(raw))
    for c,y in blocks.items():
        o=data['colors'][c]
        assert all(u['scaled_error'] and float(u['scaled_error'])<1.e-40 for u in o['values'].values())
        d=P(list(map(Q,o['D'])));a=decode(o['simple']);p=decode(o['primitive'])
        check(y,shp.H,d,a,p)
        d2,a2,t2=hermite(y,shp.H);check(y,shp.H,d2,a2,t2)
        assert len(basis(a))==len(basis(a2))==o['size']
        assert abs(fred(a,shp.H)/real(d(0))-mp.mpf(o['values']['0']['vint']))<1.e-39
rv=read('v7energy_rv')
assert sum(t['densities'] for t in rv.values())==1536
for src in ('RVs','RVq','RVg'):
    pair,m,c,F,phi,y=next(rows(src))
    d,a,t=hermite(y,F.H,phi)
    check(y,F.H,d,a,t,phi)
assert proof(interior())==(23,[])
assert float(read('v7third')['max_scaled_error'])<1e-12
assert max(float(z['scaled_delta']) for t in read('v7twice') for z in t['groups'])<1.e-26
assert cert()==read('v7jac')
for src in ['RRi','RRq','RRs','RRg']:
    saved=read('v7li_'+src+'-1')
    assert all(float(x['outer'])<1e-36 and float(x['inner'])<1e-36 for x in saved.values())
    if src=='RRq':
        for c,L,B,ls,ob in expand(sample(5),(0,2),1,list(rrblocks(src))):
            val=closed(L,B,ls)
            for i,k in enumerate(['constant','eps']):
                assert abs(val[i]-mp.mpf(saved[c][k]))<1.e-36
a=evaluate(obs='I0')
assert abs(a['probe']*3-3481.777651141652)<1.e-7
assert abs(a['A4_A5_1e10_probe']*3-3464.275)<.002
assert a['C_point']=='INCOMPLETE' and a['status']=='MIXED_CUT'
for n,nf,e in ((2,2,[1,-1]),(3,3,[2,-1,-1]),(5,2,[1,2])):
    assert math.isfinite(evaluate(obs=.5,N=n,nf=nf,charges=e)['probe'])
try:evaluate(obs=1/3)
except ValueError:pass
else:raise AssertionError('missing angular data returned silently')
print('v7 exact energy certificates, conditional phase, Li2, sextic, combined moment and missing-data guard passed')
from v7gm import connection,matrices
from v7curve import system
_,A,B,D=system(sample(5))
curve=read('v7curve')
assert curve['sextic']==str(A*B*D)
assert all(not k['average_zero'] and Q(k['full_permutation_average']) for k in curve['residue_difference_times_sqrt_discriminant'].values())
F,E,M,C,_,_=connection()
assert matrices(M)==read('v7gm')['M'] and C==read('v7gm')['primitives']
assert max(x['scaled_error'] for x in read('v7gm')['J'].values())<1e-8
print('Genus two, good reduction, all six permutation-averaged residues and rank-four period connection verified')
