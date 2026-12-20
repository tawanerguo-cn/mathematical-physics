"""Exact FAf sum. The two original pentagons each include all contractions."""
import json
import sympy as s
from collections import defaultdict
from v20rvjet_scalar import rows,results
from v20rvjet_line import eligible
from v20rvjet_rotate import standard
from v20jpent_join import subtotal
powers=range(-6,2)
def read(name):
    return json.loads((results/(name+'.json')).read_text(encoding='utf-8'))
def load(tag):
    tab=read('v20rvjet_FAf_'+tag)
    return {p:s.sympify(tab.get(str(p),'0')) for p in powers}
def family(E,N):
    if N==(0,1,3,7,15):return 'pent'+str(E[-1])
    if N==(0,1,3,7):return 'one' if max(E)>7 else 'iso'
    if N==(0,1,3,11):return 'tri'
    if N in ((0,1,7,15),(0,3,7,15)):return 'eiks'
    if max(E+N)<8:return 'splitlower'
    if standard(E,N)or eligible(E,N):return 'known'
    assert N in ((0,3),(0,1,3))
    return 'cross'
def assemble():
    keys=defaultdict(list)
    for c,E,N,P in rows():
        if c=='FAf':keys[family(E,N)].append([c,list(E),list(N)])
    sizes={k:len(v)for k,v in keys.items()}
    assert sizes==dict(splitlower=10,iso=2,known=18,cross=12,eiks=4,one=2,tri=2,pent7=1,pent14=1),sizes
    V={k:(subtotal(int(k[4:]))if k.startswith('pent')else load(k))for k in keys}
    old=read('v20rvjet_split')['values']
    dd={}
    for tag,src in [('iso','box'),('splitlower','bubble_triangle'),('known',None)]:
        if src:ref=[s.Float(x,39)for x in old[src]['FAf']]
        else:ref=[sum(s.Float(read('v20rvjet_'+p)['values']['connected']['FAf'][i],39)for p in ('line','rotate'))for i in range(8)]
        dd[tag]=max(float(abs(V[tag][p].evalf(39)-x))for p,x in zip(powers,ref))
        assert dd[tag]<1e-14,(tag,dd[tag])
    A={p:s.expand(sum(v[p] for v in V.values()))for p in powers}
    K={p:16*(-1 if p%2 else 1)*v for p,v in A.items()}
    return dict(scope='All 52 FAf families of bare A3,RV,b, with b=-epsilon. K3q3_epsilon is 16 times A after sign conversion. Pentagon descendants are included once.',families_by_class=keys,sizes=sizes,subtotals_A3_RV_b=V,max_abs_difference_A3_RV_b=dd,A3_RV_b=A,K3q3_epsilon=K,K3q3_epsilon_decimal={p:str(v.evalf(78))for p,v in K.items()})
if __name__=='__main__':
    out=assemble()
    print(out['K3q3_epsilon'],out['K3q3_epsilon_decimal'],out['max_abs_difference_A3_RV_b'])
    (results/'v20rvjet_exact_FAf.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
