"""Checks on the 11 assembly and 00 directional pinches, independent of the projective transport."""
from pathlib import Path
from math import prod,factorial
from collections import defaultdict
from flint import fmpq as Q
from itertools import combinations
import json
import sympy as sy
base=Path(__file__).resolve().parents[1]/'results'

def read(name):return json.loads((base/('v20'+name+'.json')).read_text(encoding='utf8'))
def mon(vals,e):return prod((v**int(n)for v,n in zip(vals,e)),start=Q(1))
def point(t):
    p,q,f,x,y,z=t
    return (p,q,f,x,y,z,1-x,1-y,1-z)

def divcheck():
    from v20rmv_cut import colors,maximal,prim,division
    from v20rvjet_rat import b,R
    total=0
    for c in colors:
        for l in (0,1):division(c,l)
        for d in range(3):
            j=5 if d==1 else 0
            for vals in (point((Q(1,3),Q(2,7),Q(8,21),Q(1,4),Q(1,3),Q(5,12))),
                         point((Q(1,5),Q(1,7),Q(23,35),Q(3,7),Q(2,7),Q(2,7)))):
                target=sum((v*mon(vals,p)for p,v in maximal(c,d).items()),R())
                actual=sum((v*mon(vals,p)*(p[j]+(1,4,-2)[d]*b+int(d==1))for p,v in prim(c,d).items()),R())
                assert not (target-actual),(c,d,target-actual)
                total+=1
    return total

def pinches():
    import v20rmv_pinch as p
    ctx=p.Qctx;u=p.u
    def moment(g,n):
        D=defaultdict(lambda:Q(0))
        for e,v in g.terms():
            assert not any(e[:8])and not e[-1]
            D[sum(e)]+=v*prod(factorial(i)for i in e[8:-1])
        return sum((v/factorial(q+n-1)for q,v in D.items()),Q(0))
    total=0
    for N in ((0,1,5,7,15),(0,1,5,13,15)):
        for x,y,t in ((Q(1,4),Q(1,3),Q(3,8)),(Q(3,7),Q(2,7),Q(5,6))):
            v=(x,y,1-x-y,t,1-t,x+y,1-x,1-y)
            masses={3:0,5:x*t,6:y*t,9:x*(1-t),10:y*(1-t),12:1-x-y,7:(x+y)*t,11:(x+y)*(1-t),13:1-y,14:1-x,15:1}
            F=sum((u[i]*u[j]*masses.get(N[i]^N[j],0)for i,j in combinations(range(5),2)),ctx.constant(0))
            U=[ctx.constant(e)for e in v]+list(u)+[ctx.constant(0)]
            sig=sum((w.compose(*U)*sg*F.derivative(8+i)for i,sg,w in p.faces(N)),ctx.constant(0))
            assert sig==x*y*(t if N[3]==7 else 1)*sum(u)
            for q in (1+u[0]-2*u[4]+3*u[1]*u[3],u[0]*u[1]*u[2]+2*u[3]**2+u[4]):
                W=p.reduce0(N,{-1:(p.O,q)})
                ans=Q(0)
                for (j,a),(lo,g)in W.items():
                    assert not any(lo[8:])
                    face=F.subs({str(u[j]):0})
                    ans+=mon(v,lo)*moment(g.compose(*U)*face**(-a),4)/prod(range(a,-1))
                assert ans==moment(q*F,5),(N,q,ans,moment(q*F,5))
                total+=1
    return total
def coverage():
    A=read('rmv')
    assert (A['families'],A['rays'],len(A['pairwise']))==(1016,2418,73)
    assert {k:len(v)for k,v in A['rows'].items()}=={'00':965,'01':240,'10':425,'11':788}
    rows=read('rmv_pen')
    assert {r['id']for r in rows if not r['k']}=={r['id']for r in read('r01pent_sum')['groups']}
    assert sum(r['k']for r in rows)==12
    T=defaultdict(int)
    for name in ('r11low_sum','r11tri_sum','r11box_sum','r01pent_sum','rmv_7_sum'):
        for c,n,d,j,v in read(name)['terms']:
            assert n==d==0
            T[c,j]+=sy.sympify(v)
    R={(c,j):sy.sympify(v)for c,n,d,j,v in read('rmv_11_sum')['terms']if not n}
    assert all(not sy.expand(T[k]-R.get(k,0))for k in set(T)|set(R))
    assert {c:v for (c,j),v in R.items()if j==-4}=={'FFF':sy.Rational(-1,5),'FFA':sy.Rational(7,40),'FAA':sy.Rational(-93,80)}
    assert all(not v.free_symbols for v in R.values())
    return len(R)
def check():
    result={'NLP11':coverage(),'pinches':pinches(),'primitives':divcheck(),'exact_divisions':8}
    (base/'v20rmv_check.json').write_text(json.dumps(result,indent=1)+'\n',encoding='utf8')
    print(result)
if __name__=='__main__':check()
