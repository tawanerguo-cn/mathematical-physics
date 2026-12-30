"""The terms retaining all three masses after the angular Gram reduction."""
from v20endFASred import read,groups,results
from v20endFApoleang import canceled,raw
from v20endFAassemble import vertical,runh,formwords,exact
from v20endFApoly import evaluate4
from v20endFAred import red1
from v20endFAtransport import integrate
from v20endFAtable import read as load
import sympy as sy
import json

def table():
    V=[]
    for c in (0,1,2):
        for (I,p,J),T in read(c).items():
            if I!=(7,13,15):continue
            assert not J
            for j,X,d,z,_ in T:
                if 1 in p or 4 in p:
                    assert d[3]==0 and min(d[1],d[4])==-1 and max(d[1],d[4])==0
                    assert X[3]>=-1 and d[2]>=0
                V.append((c,j,X,d,int(z.p),int(z.q)))
    groups()[760]=[7,13,15],[],V
    for c in (0,1,2):assert not list(canceled(760,c))
def run(cols):
    table()
    for c in cols:
        if not (results/f'v20endFAcore_760_{c}.json').exists():
            red1(760,c,False)
            integrate(760,c)
        for t in (0,1):
            if c==1:
                reconstruct(t)
                continue
            for name,op in (('pole',evaluate4),('vert',vertical),('hor',runh),('word',formwords),('poleexact',exact)):
                path=results/f'v20endFA{name}_760_{t}_{c}.json'
                if not path.exists():op(760,t,c)
        subtotal(c)
def reconstruct(t):
    # An exact dependence between the four color numerators after Gram reduction.
    from collections import defaultdict
    from v20endFAcollect import angular,scale,sumv,b
    d=b**3-20*b**2+7*b+4
    n=b**3+2*b**2+9*b-8
    q=8*(b-1)*(b**2-4*b+11)
    row={0:d,1:-2*n,2:-q,4:-(1+b)*q/2}
    P=defaultdict(int)
    for c,h in row.items():
        for (I,p,J),T in read(c).items():
            if I!=(7,13,15)or 1+3*t not in p:continue
            for j,X,D,z,_ in T:P[X,D]+=sy.Rational(str(z))*h*b**j
    assert P and not any(sy.expand(z)for z in P.values())
    v=sumv(*(scale(angular(760,t,c),h/(2*n))for c,h in row.items()if c!=1))
    obj=dict(index=760,case=t,color=1,powers=list(v),b=list(map(str,v.values())),
             epsilon=[str((-1)**(j%2)*z)for j,z in v.items()],
             method='degree-by-degree rational identity of the four weighted numerator tensors')
    path=results/f'v20endFApoleexact_760_{t}_1.json'
    if path.exists():
        old=angular(760,t,1)
        assert all(sy.expand(old[j]-z)==0 for j,z in v.items())
    else:path.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
def subtotal(c):
    parts=[]
    for n in [f'v20endFAcore_760_{c}.json']+[f'v20endFApoleexact_760_{t}_{c}.json'for t in (0,1)]:
        v=load(n)
        parts.append({j:sy.sympify(z)for j,z in zip(v['powers'],v['b'])})
    out={j:sy.expand(sum(v.get(j,0)for v in parts))for j in range(-7,2)}
    if c==4:
        assert all(sy.expand(out[int(j)]-sy.sympify(z))==0 for j,z in load('v20endFAover.json')['b'].items())
    else:
        assert not any(z.free_symbols for z in out.values())
        counts=sum(len(V)for (I,p,J),V in read(c).items()if I==(7,13,15))
        obj=dict(color=c,records=counts,B='(1-b)*(1-2*b)*(1-3*b)',b=out)
        (results/f'v20endFAShigh_{c}.json').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import sys
    run(list(map(int,sys.argv[1:]))or [0,2,1])
