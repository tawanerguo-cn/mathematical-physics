"""All ten detector pairs, finite geometric order. Dimension reconstructed exactly at J=1."""
from cdr_phase import *
from flint import fmpq_poly as Poly
from itertools import permutations
from collections import Counter
import json,time,sys
labels={'i':['FFF','FFA','FAA'],'q':['FFf','FAf'],'g':['FFF','FFA','FAA'],'s':['S']}
edges=list(combinations(range(5),2))
maps=[tuple(edges.index(tuple(sorted((p[i],p[j])))) for i,j in edges) for p in permutations(range(5))]
orbits={}
def orbit(m):
    if m not in orbits:
        t=tuple(sorted(set(tuple(m[k] for k in line) for line in maps)))
        for a in t:orbits[a]=t
    return orbits[m]
def sym(P):
    v=defaultdict(F)
    for m,a in P.to_dict().items():
        t=orbit(tuple(map(int,m)))
        v[t[0]]+=a
    u={}
    for k,a in v.items():
        if a:
            y=a/len(orbits[k])
            u.update(dict.fromkeys(orbits[k],y))
    return ctx(5).from_dict(u)
def make(family,D,J=1):
    import importlib
    p=importlib.import_module('cdr'+family+'5')
    return p.poly(D,J)
def samples(family,h,J=1):
    D=2+2*h
    a=Projection(D)
    result={}
    for name,P in zip(labels[family],make(family,D,J),strict=True):
        assert J>1 or all(sum(q)<=4 for q in P.monoms())
        U=sym(P)
        result[name]=dict(rows=a.transform(a.reduce(U,0,1)*10),inc=a.inclusive(U))
        if h==1 and J==1:
            assert result[name]['rows']==a.sum(P)
            assert result[name]['inc']==a.inclusive(P)
    return result
def den(h):
    return (2*h+1)*(2*h+3)*prod(3*h+j for j in range(4))*prod(6*h+2+j for j in range(8))
def interpolate(xs,ys):
    X=Poly([0,1]);z=Poly([])
    c=list(ys)
    for i in range(1,len(xs)):
        for j in range(len(xs)-1,i-1,-1):c[j]=(c[j]-c[j-1])/(xs[j]-xs[j-i])
    for x,v in zip(xs[::-1],c[::-1]):z=z*(X-x)+v
    return z
def enc(p):
    return [[int(x.p),int(x.q)] for x in p.coeffs()]
def dec(p):
    return Poly([F(a,b) for a,b in p])
def reconstruct(family):
    start=time.time()
    # The unmeasured inclusive ratio is reconstructed separately below, by direct sampling only.
    grid=list(map(F,range(1,20)))+[F(5,4),F(11,9),F(21)]
    ss=[]
    for h in grid:
        ss.append(samples(family,h))
        print('sample',family,h,[len(v['rows']) for v in ss[-1].values()],round(time.time()-start,3),flush=True)
    ret={}
    for name in labels[family]:
        q=[s[name]['rows'] for s in ss]
        tab=[]
        for key in sorted(set().union(*q)):
            y=[c.get(key,F(0))*den(h) for h,c in zip(grid,q)]
            p=interpolate(grid[:19],y[:19])
            assert all(p(h)==v for h,v in zip(grid,y))
            if p:tab.append([*key,enc(p)])
        ret[name]=dict(rows=tab,max_degree=max([len(t[-1])-1 for t in tab]+[-1]),
                      inclusive_unit_volume={str(h):str(v[name]['inc']) for h,v in zip(grid,ss)})
    return dict(family=family,order=1,variable='h=(D-2)/2',
        scope='Unsubtracted finite geometric order. Sum of 10 unordered pairs. Use cdr_phase.Projection.norm() once.',
        rows='e,l,r,numerator polynomial ascending [p,q]. Divide by common denominator, multiply phase and angular factors.',
        denominator=enc(den(Poly([0,1]))),components=ret)
def rows(data,name,h):
    return {(e,l,r):dec(p)(h)/den(h) for e,l,r,p in data['components'][name]['rows']}
def filename(family):return ROOT/f'results/cdr_proj_{family}5.json'
def load(family):return json.loads(filename(family).read_text())
if __name__=='__main__':
    for family in sys.argv[1:] or ['i','q','s','g']:
        data=reconstruct(family)
        filename(family).write_text(json.dumps(data,separators=(',',':'))+'\n')
