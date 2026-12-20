"""All 7/15 and 7/15/15 forests of the bare four-particle jet, colours 0..2."""
from collections import defaultdict,Counter
from pathlib import Path
from functools import lru_cache
import json,gc,time,sys
import sympy as sy
from v20treecalc import cases,topo,Geometry,ctx,vectors,action,mzv,sumrows,normalise,results,colors,Q
from v20star import Star
from v20fraction import FractionChart
from v20rayaudit import audit
COLS=(0,1,2)
EXCLUDE=((0,2),(0,1,2),(0,2,3))
def eligible(key):
    I,p,J=key
    if I not in ((7,15),(7,15,15)) or p in EXCLUDE:return False
    topo(p)
    return True
def key(v):return tuple(v['I']),tuple(v['edges']),tuple(v['J'])
def prefer(k):return FractionChart if len(k[1])==2 and 4 in k[1]else Star
def textkey(k):return '|'.join(','.join(map(str,z))for z in k)
def domain():
    data=defaultdict(dict)
    for c in COLS:
        for k,v in cases(c).items():
            if eligible(k):data[k][c]=v
    assert [sum(len(d.get(c,()))for d in data.values())for c in COLS]==[4363,9389,11712]
    return data
def row(v):
    z=defaultdict(Q)
    for j,X,U,w,idx in v:z[j,X,U]+=w
    return {k:u for k,u in z.items()if u}

def rank(data):
    """Test exact rational linear dependence of the original numerator rows."""
    basis={};dep={}
    for c in sorted(data,key=lambda h:(len(data[h]),h)):
        x=row(data[c]);y={c:Q(1)}
        for j,(v,u)in basis.items():
            m=x.get(j,0)
            if not m:continue
            for a,b in v.items():x[a]=x.get(a,Q(0))-m*b
            for a,b in u.items():y[a]=y.get(a,Q(0))-m*b
        x={k:q for k,q in x.items()if q}
        if not x:
            assert y[c]==1
            dep[c]={d:-v for d,v in y.items()if d!=c and v}
        else:
            j=next(iter(x));f=x[j]
            basis[j]=({a:b/f for a,b in x.items()},{a:b/f for a,b in y.items()if b})
    return dep

def setup(k,c,v,mode=None):
    if mode is None:mode=prefer(k)
    R=mode(*k)
    D,E=R.lean(R.expression(c,v))
    paths=R.paths(D)
    order=paths[0][1]if paths else tuple(sorted(R.vars)[:-1])
    # Even if no path is found the audit needs a projective gauge in x_0..x_3.
    if not paths:order=tuple(j for j in sorted(R.vars)if j!=1)
    if not E:return D,E,paths,dict(rays=0,bad=[],zero=True)
    rays=audit(D,E,list(order),False)
    bad=[r for r in rays if r[1]==0 and r[2]<=0]
    return D,E,paths,dict(rays=len(rays),bad=bad)

def scan():
    ctx.cap=max(ctx.cap,14)
    data=domain();n=m=0
    for k,T in sorted(data.items(),key=lambda t:(len(t[0][1]),t[0])):
        dep=rank(T);m+=len(dep)
        for c,d in T.items():
            try:
                D,E,P,a=setup(k,c,d)
                if not P or a['bad']:print('issue',k,c,'paths',len(P),'audit',a,flush=True)
            except Exception as e:print('fail',k,c,type(e),e,flush=True)
            n+=1
        gc.collect(0)
    print('cases',len(data),n,'dependent',m,flush=True)

def base(k,c,v):
    id0,={a[-1]for a in v}
    return dict(I=k[0],edges=k[1],J=k[2],color=c,count=len(v),id=id0)

def result(q,S):
    q['b']={str(i):str(sy.expand(z))for i,z in S.items()if sy.expand(z)}
    return q

def solve(k,c,v,mode=None,index=0,show=False):
    mode=mode or prefer(k)
    D,E,P,a=setup(k,c,v,mode)
    if not P or a['bad']:return None
    order=P[index][1]
    n=len(order);N=n+2
    assert all(f.prec>N for f in E.values())
    q=base(k,c,v);q.update(method=mode.__name__,order=order,audit=a)
    A=vectors(E,N)
    V=action(D,A,order,mzv(N),N,show)
    return result(q,normalise(V,n))

def dependent(k,c,v,R,out):
    if any((k,i)not in out for i in R):return None
    q=base(k,c,v);q.update(method='linear',weights={i:str(t)for i,t in R.items()})
    W=defaultdict(int)
    for i,t in R.items():
        for j,u in out[k,i]['b'].items():W[int(j)]+=sy.Rational(str(t))*sy.sympify(u)
    return result(q,W)

path=results/'v20jseven_rows.json'
def stored():
    if not path.exists():return {}
    rows=json.loads(path.read_text(encoding='utf8'))['rows']
    D={(key(v),v['color']):v for v in rows}
    assert len(D)==len(rows)
    return D
def commit(out):
    tmp=path.with_suffix('.part')
    data=dict(orders='b=-epsilon',count=sum(u['count']for u in out.values()),rows=list(out.values()))
    tmp.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    tmp.replace(path)
def run(engine=solve,only=lambda k,c:True):
    ctx.cap=max(ctx.cap,14)
    data=domain();out=stored();t=time.monotonic()
    for k,T in sorted(data.items(),key=lambda a:(len(a[0][1]),4 in a[0][1],len(a[0][2]),sum(map(len,a[1].values())),a[0])):
        dep=rank(T)
        for c in sorted(T,key=lambda c:(c in dep,c)):
            if (k,c)in out or not only(k,c):continue
            print('start',k,c,len(T[c]),flush=True)
            try:
                if c in dep:q=dependent(k,c,T[c],dep[c],out)
                else:q=engine(k,c,T[c])
            except (AssertionError,NotImplementedError,ValueError,IndexError,ArithmeticError) as err:
                print('exception',k,c,type(err).__name__,str(err)[:180],flush=True)
                q=None
            if q is None:
                print('skip',k,c,flush=True)
                continue
            out[k,c]=q
            commit(out)
            print('ok',k,c,len(out),sum(v['count']for v in out.values()),round(time.monotonic()-t,2),flush=True)
        gc.collect()
if __name__=='__main__':
    if '--scan'in sys.argv:scan()
    else:run(only=lambda k,c:4 not in k[1])
