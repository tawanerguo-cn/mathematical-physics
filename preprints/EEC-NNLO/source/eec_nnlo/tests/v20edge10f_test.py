"""Check separate mass kernels, projective Jacobian and optional original-gauge transport."""
import json
from math import prod
import sys

import sympy as sy
from v20edge10f import (inputs, solve, K1, K2, FractionChart, plus, keys, partition,
                        chart, Set, results, ctx)
from flint import fmpq as Q


def evaluate(D,A,pt):
    val={f:sum(c*prod(pt[i]**n for i,n in enumerate(m) if n) for m,c in f)for f in D}
    twist=prod(val[f]**int(D[f][0,0])for f in D)
    vals=[val[f]for f in Set(D).keys]
    h=sum(v*prod(y**j for y,j in zip(vals,k)if j)for k,v in A.items())
    return twist,h


def test():
    ctx.cap=16
    doc=json.loads((results/'v20edge10f.json').read_text(encoding='utf8'))
    assert doc['divided_by_G'] is False
    for c in range(3):
        row=doc['colors'][str(c)]
        D,A,meta=inputs(c)
        assert all(row[k]==v for k,v in meta.items())
        assert row['original_audit']==row['audit']==dict(rays=19,unregulated=[])
        assert row['terminal']['crossing_checks']>0
        assert row['terminal']['roots']==['0','1','-1']
        assert all(row['b'][str(i)]=='0' for i in (-5,-4))
        assert row['b']['-3']==('0','0','-2')[c]
        assert set(row['b'])==set(map(str,range(-5,2)))
        # Separate bare factors differ by u before changing any variable.
        _,H=partition(keys[1],c)
        R,S=FractionChart(*K1),FractionChart(*K2)
        assert R.K.keys==S.K.keys
        T=R.expression(c,H[K1])
        U=S.expression(c,H[K2])
        q,p=R.K.product([(R.u,1)])
        assert q==1 and len(T)==len(U) and all(not (v-U[plus(k,p)])for k,v in T.items())
        # Evaluate both rational functions over Q at nonsingular positive points.
        D2,A2=chart(D,A)
        for offset in [1,4]:
            pt=[Q(offset+i,i+2)for i in range(12)]
            pt[1]=Q(1)
            src=pt[:]
            h=1+pt[10]
            for j in (0,2,3,4):
                src[j]*=h
            t0,y0=evaluate(D,A,src)
            t1,y1=evaluate(D2,A2,pt)
            assert t0==t1 and not (y0*h**4-y1)
    print('3 mass pairs, exact projective changes, Laurent support and terminal checks passed',flush=True)


def independent():
    original=solve(2,(2,11,0,4,10,1),True,rescale=False)
    ref=json.loads((results/'v20edge10f.json').read_text(encoding='utf8'))['colors']['2']
    assert all(sy.expand(sy.sympify(v)-sy.sympify(ref['b'][j]))==0
               for j,v in original['b'].items())
    original.update(equal=True,reference='v20edge10f.json / colors / 2')
    (results/'v20edge10f_check.json').write_text(json.dumps(original,indent=2)+'\n',encoding='utf8')
    print('Original gauge s=1, reversed u and e order, 7 Laurent coefficients exactly equal')


if __name__=='__main__':
    test()
    if '--transport' in sys.argv:
        independent()
