"""Original unreflected J10 kernel versus two changed coordinates; optional reversed integration."""
import json
import sys
import sympy as sy
from flint import fmpq as Q
from v20edge10f_test import evaluate
from v20edge10f import FractionChart, audit0
from v20edge10x import keys, K, solve, ctx, parent_ratio, partition, results


def test():
    ctx.cap=16
    path=results/'v20edge10x.json'
    doc=json.loads(path.read_text(encoding='utf8'))
    assert not doc['divided_by_G']
    for c in range(3):
        R=FractionChart(*K)
        _,H=partition(keys[1],c)
        D,A=R.lean(R.expression(c,H[K]))
        before=audit0(D,A,(11,3,0,4,7,2))
        D2,A2,meta=parent_ratio(c)
        assert meta['count_per_mass']==(46,107,135)[c]
        row=doc['colors'][str(c)]
        assert all(row[k]==v for k,v in meta.items())
        assert row['terminal']['crossing_checks']>0
        assert not row['audit']['unregulated']
        assert set(row['b'])==set(map(str,range(-5,2)))
        for off in (1,4):
            pt=[Q(off+i,i+2)for i in range(12)]
            pt[1]=Q(1)
            x,y,r,s=pt[:4]
            d=pt[8]
            src=pt[:]
            src[0],src[7]=x/(1+d),x*d/(1+d)
            src[2],src[3]=r*s/(1+s),r/(1+s)
            jac=x*r/((1+s)**2*(1+d)**2)
            t0,y0=evaluate(D,A,src)
            t1,y1=evaluate(D2,A2,pt)
            assert t0==t1 and not (y0*jac-y1)
        print('c',c,'original',before,'two exact rational points verified',flush=True)


def independent():
    order=(3,11,8,4,0,2)
    alt=solve(2,order,True,rescale=False,source=parent_ratio)
    ref=json.loads((results/'v20edge10x.json').read_text(encoding='utf8'))['colors']['2']
    assert all(sy.expand(sy.sympify(v)-sy.sympify(ref['b'][j]))==0
               for j,v in alt['b'].items())
    alt.update(equal=True,reference='v20edge10x.json / colors / 2')
    (results/'v20edge10x_check.json').write_text(json.dumps(alt,indent=2)+'\n',encoding='utf8')
    print('Reversed s,w with y=1, seven Laurent coefficients exactly equal')


if __name__=='__main__':
    test()
    if '--transport' in sys.argv:
        independent()
