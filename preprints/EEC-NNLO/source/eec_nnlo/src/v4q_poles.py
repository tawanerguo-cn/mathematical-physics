"""Independent pole prediction from the D-dimensional tree color correlations."""
from itertools import product,combinations
from math import prod
from functools import lru_cache
from collections import defaultdict
import sys,gzip,json,time,hashlib
import v4b_tree as b
from v4q_check import born,spin,traces
from v4q_ibp import (ROOT,F,Q,D,EDGES,Reduction,POINTS,point,encode,load,poles)

def bq(r):
    out=[]
    for k in 'DXY'+'S':
        value=Q()
        for i,j in product((1,-1),repeat=2):
            w,ds=traces(born(i),k,j)
            g=sum(c*D**int(e[0])*prod(s**int(v) for s,v in zip(r.S,e[1:7]))
                  for e,c in spin(w).terms())
            value+=g/(16*prod(r.mass[d] for d in ds))
        out.append(value)
    d,x,y,h=out
    assert d==b.at(r.S,D)[3]
    return d,-x-y,h

@lru_cache(None)
def m11():
    z=list(b.ordered(2,3))
    m=tuple(b.C.gens()[EDGES.index(e)] if e in EDGES else b.C.constant(0)
            for e in combinations(range(5),2))
    return [(n,p.compose(*m),ds) for a,c in product(z,repeat=2) for n,p,ds in b.trace(a,c)]

def bg(r):
    u,v,ghost,_,_=b.at(r.S,D)
    h11=-sum(p(*r.S)*D**n/(128*prod(r.mass[d] for d in ds)) for n,p,ds in m11())+ghost
    h12=-v-ghost
    h22=u-2*h12-h11
    return h11,h12,h22

def expected(ch,r):
    out=defaultdict(dict)
    def put(c,key,v):
        if v:out[c][key]=v
    def atom(c,g,dl,sl,t12,t13,t14,t34=None):
        if t34 is None:t34=t12
        put(c,'double',dl*g[0])
        put(c,'single',dl*g[1]+sl*g[0])
        for key,t in zip((3,5,9,6,10,12),(t12,t13,t14,t14,t13,t34)):
            put(c,key,-2*t*g[0])
    if ch=='q':
        d,x,h=bq(r)
        atom('FFF',x,-4,-6,-1,1,-1)
        atom('FFA',x,2,F(20,3),1,F(-3,2),1)
        atom('FAA',x,0,F(-11,6),F(-1,4),F(1,2),F(-1,4))
        atom('FFf',d,-4,-6,-1,2,-2)
        atom('FAf',d,0,F(11,3),F(1,2),-1,F(1,2))
        atom('Fff',d,0,F(-4,3),0,0,0)
        for c,w in [('FFf',F(-4,3)),('FAf',F(2,3))]:
            out[c]['single']+=w*x[0]
        atom('S',h,0,0,0,F(1,16),F(-1,16))
    else:
        a,t,b2=bg(r)
        u=a+2*t+b2;v=-t
        atom('FFF',u,-2,-3,-1,0,0,0)
        out['FAf']={}
        put('FFA','double',-2*(u[0]+v[0]))
        put('FFA','single',-2*(u[1]+v[1])-3*v[0])
        put('FAA','double',-2*v[0])
        put('FAA','single',-2*v[1])
        for key in (5,9,6,10):
            put('FFA',key,u[0])
            put('FAA',key,-(2*t[0]+(b2[0] if key in (5,10) else a[0]))/2)
        put('FFA',3,-2*(u[0]-v[0]))
        put('FFA',12,0)
        put('FAA',3,-v[0]+u[0]/2)
        put('FAA',12,v[0]+u[0]/2)
    return dict(out)

def check_point(ch,S,obj):
    r=Reduction(S)
    mat=r.reduce(obj)
    raw={c:poles(x) for c,x in mat.items()}
    target=expected(ch,r)
    assert not any(a[0] for tab in mat.values() for m,(a,b) in tab.items() if len(m)==6)
    for c in sorted(set(raw)|set(target)):
        for key in set(raw.get(c,{}))|set(target.get(c,{})):
            a=raw.get(c,{}).get(key,F(0));b=target.get(c,{}).get(key,F(0))
            if a!=b:print('difference',c,key,a,b,a-b,flush=True)
    assert raw==target
    return dict(S=list(map(str,S)),poles={c:{k:str(v) for k,v in w.items()} for c,w in raw.items()},basis=encode(mat))

def run(ch,ids=range(3)):
    name='v4'+ch+'_kernel.json.gz'
    path=ROOT/'results'/name
    obj=load(ch+'_kernel')
    points=[]
    for i in ids:
        start=time.monotonic()
        p=check_point(ch,point(POINTS[i]),obj)
        print(ch,i,'pole match',list(p['poles']),time.monotonic()-start,flush=True)
        points.append(p)
    rec=dict(name=name,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),points=points)
    out=ROOT/'results'/('v4q_ibp_'+ch+'.json.gz')
    with out.open('wb') as stream,gzip.GzipFile(fileobj=stream,mode='wb',mtime=0) as fp:
        fp.write(json.dumps(rec,separators=(',',':')).encode())
if __name__=='__main__':
    for ch in (sys.argv[1:] or ['q','g']):run(ch)
