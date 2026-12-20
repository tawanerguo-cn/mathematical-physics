"""Cheap table and sector checks for the six squared triple-mass shapes."""
from v20rb7 import *
from v20rb7_solve import master,contig
from v20rb7_check import direct
from decimal import Decimal as D
from pathlib import Path
import json

def load(suffix):
    return json.loads((root/'results'/('v20rb7'+suffix+'.json')).read_text(encoding='utf-8'))

def test_ledger():
    tab=load('')
    T=data()
    assert tuple(tab['ids'])==IDS
    assert tab['masks']==[list(m)for i,m,R0 in T]
    assert tab['records']==sum(len(R0)for i,m,R0 in T)==4805
    shape=tab['shapes']
    assert len(shape)==6
    for i,e,terms0 in T:
        assert set(shape[','.join(map(str,e))]['0.5'])=={colors[k]for k,*_ in terms0}
    for c,v in tab['values']['0.5'].items():
        for j,u in enumerate(v):
            total=sum(D(d['0.5'].get(c,['0']*7)[j])for d in shape.values())
            assert abs(total-D(u))<D('2e-20')*(1+abs(total))
    low=load('_0');high=load('_1')
    assert high['sum']==tab['values']
    assert {k:v for k,v in high.items()if k!='sum'}==shape
    errors=[abs(D(r)-D(s))/(1+abs(D(s)))for k,t in high.items()for c,v in t['0.5'].items()
            for r,s in zip(low[k]['0.5'][c],v)]
    assert max(errors)<D('7e-13') and abs(float(max(errors))-tab['scaled_shift'])<1e-22
    assert len(tab['M1_checks_b043'][-1]['relative'])==18
    assert tab['M1_checks_b043'][-1]['max_relative']<7e-13

def test_numerator():
    e=Ring.get(tuple('a'+str(i)for i in range(10)))
    X=e.gens()
    mass=sum(X[i]for i in (0,1,2,4,5,7))
    tri=X[0]+X[1]+X[4]
    total=sum(X)
    raw=data((583,))[0][2]
    for j,k in enumerate((27,72,63,18)):
        pol=e.from_dict({tuple(map(int,m)):Q(p,d)for c,n,m,p,d in raw if n==j})
        assert pol==Q(k,4)*((mass-tri)*(total-mass)-mass*X[9])
    q=load('_check')
    assert q['direct'][-1]['relative']<2e-12
    assert abs(direct(q['h'],.5,8)/q['fuchs']-1)<5e-8

def test_contig():
    ctx.prec=230
    h=C('1.043')
    lim=(-2,2,-6,2,6)
    base=master(h,lim,125)
    reduce=contig(h,lim,base)
    for key in ((0,2,-4,0,4),(2,5,-2,1,4),(-1,3,-2,0,0)):
        direct=master(h,key,125).v[0,0]
        val=sum(half**j*w*base.v[k,0]for (j,k),w in reduce(*key).items())
        assert abs(val-direct)<R('1e-26')*(1+abs(direct))

if __name__=='__main__':
    test_ledger()
    test_numerator()
    test_contig()
    print('six RR shapes, 18 color blocks, both contours, direct angular test and contiguous shifts OK')
