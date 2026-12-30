"""Check the finite rapidity columns without regenerating the original trace tables."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
import json
from itertools import product
from v20backrad_two import intB as leading
from v20backrad_high import results,colors,intB,setzeta,rr,rvone,convert,readwide,rawdiag,rvdiag,P,Q
import sympy as s

def exact_betas():
    setzeta(1,1)
    n=0
    for u,v,d,e in product(range(-5,5),range(-5,5),range(-3,1),range(-3,1)):
        lhs=intB(u,v,d,e).truncate(2)
        rhs=leading(u,v,d,e)
        assert lhs==rhs,(u,v,d,e,lhs,rhs)
        n+=1
    print('Incomplete Beta reduction',n)
def target(key,a,c):
    n=4 if key=='rvone'else 3
    t=json.loads((results/f'v20backrad_high_{key}.json').read_text(encoding='utf8'))
    ans={}
    for j,color in enumerate(colors):
        for name in ('lp','nlp'):
            p=t[color][name]
            assert len(p)==n+1
            def check(x):
                e=s.sympify(x).subs(s.zeta(3),c).subs(s.pi**2,6*a)
                return Q(str(e))
            ans[name,j]=P(list(map(check,p)))
    return ans
def compare(key,f,mask):
    n=4 if key=='rvone'else 3
    for k,v in mask.items():
        assert f[k].truncate(n+1)==v,(key,k,v,f[k])
    print('Independent interpolation point',key,len(mask)*(n+1))
def high(deep=False):
    a,c=2,-3
    setzeta(a,c)
    compare('rr',rr(),target('rr',a,c))
    if deep:
        der=rvdiag(2,rawdiag(2))
        compare('rvtop2',der,target('rvtop2',a,c))
        compare('rvtop3',rvdiag(3,rawdiag(3)),target('rvtop3',a,c))
    else:
        jets=json.loads((results/'v20backrad_deltajet.json').read_text())
        der={}
        for j in range(7):
            q=[P(list(map(Q,Z[j])))for Z in jets]
            A,B,C,D=q
            der['der',j]=A+(B-C)*a/2+((B+C)/2-A)*a*a+(D-A)*c
    for mark in ('','m'):
        compare('rvone',rvone(der,mark),target('rvone',a,c))
    R=json.loads((results/'v20backrad_fullfan.json').read_text())
    assert R['counts']==dict(rays=11326,resonant=614,ok=28,large4=92)and not R['extra']
if __name__=='__main__':
    import sys
    exact_betas()
    high('--deep' in sys.argv)

