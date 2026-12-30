"""Replay the full N=1 ledger and all saved independent checks, without large intermediates."""
from v20rfdbl import load,save,colors
from v20rfdbl_sum import total
from v20rfdbl_one import groups,proportional
from v20rfdbl_theorem import cuts,expression
from v20rfdbl_parallel import initial
from v20jetdbl_walk import initial as old
from v20jetdbl_walk import raw
from v20rayform import Set
from flint import fmpq as Q
from math import prod,comb
import json
import sympy as sy

def test_cases():
    assert load(1,'checks')==dict(n0=776,cross=load(1,'checks')['cross'],shifts=132,points=[14,14])
    assert load(1,'checks')['cross']<2e-12
    assert load(1,'ind_check')[-1]['scaled']<5.e-6
    assert max(load(1,'parallel_numeric')[-1]['absolute'])<1.e-9
    assert load(1,'dbl_FAf')['b']==load(1,'dbl_FAf_reverse')['b']
    fan=load(1,'dbl_fan')
    assert set(fan)=={'FFF','FFA','FAA','FAf'}
    assert all(not a['bad']and len(a['rays'])==12 for a in fan.values())
    for i in [0,2,9]:
        assert load(1,'one_'+str(i))['b']==load(1,'one_'+str(i)+'_fast')['b']
    assert load(1,'one_0')['b']==load(1,'one_0_packed')['b']
    G=groups(1)
    assert len(G)==42
    ratios=proportional(G)
    for i in range(len(G)):
        obj=load(1,'one_'+str(i))
        if i in ratios:
            a,r=ratios[i]
            base=load(1,'one_'+str(a))
            assert set(base['b'])==set(obj['b'])
            assert all(sy.expand(sy.sympify(obj['b'][k])-sy.Rational(str(r))*sy.sympify(y))==0
                        for k,y in base['b'].items())
        original=obj.get('proportional_to',i)
        if original in [0,2,9]:obj=load(1,'one_'+str(original)+'_fast')
        assert obj['ray_count']>0 and not obj['bad_rays']

def test_allN():
    D,P=initial(0)
    D0,P0=old(5)
    assert D==D0 and P==P0
    # At b=0 compare the raw integer shifts at two rational points.
    for vals in ((2,1,3,5,4,2),(3,2,1,4,3,1)):
        def value(f):
            return sum(c*prod(Q(v)**int(k)for v,k in zip(vals,m))for m,c in f)
        x,y,q,r,p,w=vals
        v=[value(f)for f in Set(D).keys]
        def at(A):return sum(M[0,0]*prod(g**e for g,e in zip(v,E))for E,M in A.items())
        F=[value(tuple(g.terms()))for g,_,_ in raw()]
        z=Q(x*(1+y)*q*(1+r)*(1+w),1+p)/F[11]
        for n in (1,2,3,5):
            T,A=initial(n)
            assert T==D
            expected=sum((-1)**(n-i)*p**i*comb(n+1,i)*comb(n+1,n-i)for i in range(n+1))
            if n==1:expected=expected//2
            assert at(A)==at(P)*z**n*expected
    C,_=cuts()
    checks={(j,k,h,c):expression(V)for (j,k,h,c),V in C.items()}
    saved=load(1,'allN_cut')
    assert len(checks)==len(saved['cuts'])
    for j,k,h,c,a,b in saved['cuts']:
        assert tuple(map(str,checks[j,k,h,c]))==(a,b)

def test_assembly():
    table=total()
    assert json.loads(json.dumps(table))==load(1,'total')
    assert set(table['values'])==set(colors)
    for c in colors:
        for k,w in zip(table['values'][c],table['spectrum'][c]):
            assert sy.expand(sy.sympify(k)-16*sy.sympify(w))==0

if __name__=='__main__':
    import sys
    test_allN()
    if 'intro'not in sys.argv:
        test_cases()
        test_assembly()
    print('Exact cuts, angular shifts and requested checks passed.')

