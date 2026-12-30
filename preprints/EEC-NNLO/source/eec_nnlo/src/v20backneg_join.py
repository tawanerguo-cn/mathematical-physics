"""Combine independently regulated faces. q=chi+1; E_j = [q^-j]H."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20input import colors,results
from collections import defaultdict
from hashlib import sha256
import sympy as sy
import json,sys
def source(suffix):
    return results/f'v20backneg{suffix}.json'
def read(suffix):
    return json.loads(source(suffix).read_text(encoding='utf8'))
def sum_rows(parts,h):
    v=defaultdict(lambda:sy.S.Zero)
    for f in parts:
        for c,p,k,s in read(f)['rows']:
            if k==h:v[c,p]+=sy.sympify(s)
    return {k:sy.expand(q)for k,q in v.items()if sy.expand(q)}
def pack(q,j):return [[c,j,p,str(v)]for (c,p),v in sorted(q.items())]
def add(a,b,m=1):
    y=defaultdict(lambda:sy.S.Zero,a)
    for k,v in b.items():y[k]+=m*v
    return {k:sy.expand(q)for k,q in y.items()if sy.expand(q)}
def main(partial=False):
    A=['_beta1','_box1','5_1']
    B=['_beta2','_box2','5_2simple'if partial else'5_2']
    C=['_beta3']
    e3=sum_rows(C,0)
    x=sum_rows(A,0);y=sum_rows(B,0)
    assert not add(sum_rows(A,1),e3,-2)
    diff=add(sum_rows(B,1),e3,-1)
    if not partial:assert not diff,diff
    for u,p in [(1,A),(2,B)]:
        sizes=[read(i)for i in p]
        assert sizes[0]['missed']>=sizes[1]['total']
        n5=sum(q for a,q in sizes[2]['count'])
        assert sizes[0]['missed']==sizes[1]['total']+n5+(52173 if partial and u==2 else 0)
    T=dict(scope='Negative twist residues on the balanced RV face with norm exp(-3 gamma_E b) cos(pi b)/(2(1+b) Gamma(1+b)^2). H at q=chi+1. Before the outside rapidity prefactors.',
           colors=colors,b_powers=list(range(-5,0)),format='Rows [color index, j, b exponent, value] give [q^(-j) b^p]. Missing powers and colors are zero.',
           sources={source(k).name:sha256(source(k).read_bytes()).hexdigest()for k in A+B+C},
           Xt_and_images=pack(x,2),checks=dict(Xt_single_residue_minus_twice_E3=0),
           rows=pack(e3,3))
    if partial:
        T.update(partial_XY=pack(y,2),missing='XY five-line central S=(1,2,3) only')
    else:
        T.update(XY=pack(y,2))
        T['checks']['XY_single_residue_minus_E3']=0
        T['rows']=pack(add(x,y),2)+T['rows']
    target=source('_partial'if partial else '')
    target.write_text(json.dumps(T,indent=1)+'\n',encoding='utf8')
    print(target.name,len(T['rows']))
    for t in T['rows']:print(*t)
if __name__=='__main__':main('--partial'in sys.argv)

