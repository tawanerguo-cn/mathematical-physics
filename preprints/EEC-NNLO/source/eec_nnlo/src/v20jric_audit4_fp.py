"""Exact finite parts of homogeneous fixed-shape functions in the three charts."""
from v20jric_audit4_bulk import D,E,sy,json,results
from fractions import Fraction as Q
from functools import lru_cache
from collections import defaultdict
# i=0,1,2 correspond to small angles 01,02,12.  z is the other varying angle.
other=(2,2,1)
@lru_cache(None)
def constants(a):
    assert len(a)==3 and sum(a)==-2
    z=tuple(a[i]for i in other)
    if sorted(a)==[-2,-1,1]:
        j=a.index(-2)
        # At fixed t the transverse convolution has constant term -4 with
        # h=1+3*l and powers shifted by -2*l. Remove the derivative of
        # the coefficient of t^1 at the only double pole.
        true=Q(-4)+z[j]+3*z[j]**2
        assert true in (0,-2)
    else:
        assert sorted(a)in ([-2,0,0],[-1,-1,0])
        true=Q(0)
    frozen=sum((Q(1,v+1)for v in a if v!=-1),Q(0))
    extra=sum((Q(q*q,v+2)for v,q in zip(a,z)if v!=-2),Q(0))
    return (true,frozen,true-frozen,true-frozen-extra)
def pieces(p):
    for w in sy.Add.make_args(sy.expand(sy.sympify(p,locals={'E':E,'D':D}))):
        if not w:continue
        x=int(w.as_powers_dict()[D]);y=int(w.as_powers_dict()[E])
        r=Q(str(w/(D**x*E**y)))
        yield (-2-x-y,x,y),r
def evaluate(p):
    a=[Q(0)]*4
    for k,w in pieces(p):
        a=[i+w*j for i,j in zip(a,constants(k))]
    return a
def table(c):
    data=json.loads((results/f'v20jric_audit4_bulk2_{c}.json').read_text(encoding='utf8'))
    by_N={};det={}
    for n,parts in data['by_N_detector'].items():
        t=[evaluate(p)for p in parts]
        by_N[n]=list(map(sum,zip(*t)))
        det[n]=t
    total=list(map(sum,zip(*by_N.values())))
    assert total==evaluate(data['sum'])
    print(c,total,by_N['013715'])
    if c=='FFF':assert total[0]==total[1]==total[2]==0
    if c=='FFA':assert by_N['013715'][2]==Q(49,12)
    return dict(columns=['true_FP','frozen_FP','true_minus_frozen','true_minus_frozen_with_t_derivatives_in_all_charts'],
                by_N=by_N,detector_order=data['detector_order'],by_N_detector=det,sum=total)
if __name__=='__main__':
    data={c:table(c)for c in ('FFF','FFA','FAA')}
    (results/'v20jric_audit4_fp.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
