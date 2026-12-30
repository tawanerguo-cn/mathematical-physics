"""Independent source, coordinate, recurrence and comparison checks for the mixed forests."""
from collections import Counter
from hashlib import sha256
from math import prod
import gzip
import json
import sys
from flint import fmpq as Q
from v20tree import Rat, pp, Set
import v20jthirteen as jt
from v20treecalc import checkeq
from v20jthirteen_fast import fast, compact2, canonical
from v20jthirteen_axes import axis


def source():
    T=Counter()
    with gzip.open(jt.results/"v20jet4_rows.jsonl.gz","rt",encoding="utf-8") as f:
        for i,l in enumerate(f):
            I,J,P=json.loads(l)
            if I not in ([13,15],[13,15,15]):
                continue
            for c,j,X,D,a,v in P:
                if c>2:continue
                # Independent connectivity check, including edge 01 from the measurement.
                p=tuple(k for k,w in enumerate(D) if w<0)
                roots=[0,0,2,3]
                for k in p:
                    m,n=((0,2),(0,3),(1,2),(1,3),(2,3))[k]
                    x,y=roots[m],roots[n]
                    if x==y:break
                    roots=[x if t==y else t for t in roots]
                else:
                    T[c,(tuple(I),p,tuple(J)),i]+=1
    assert len(T)==289 and sum(T.values())==23410
    return T


def table(complete=True):
    T=source()
    G=jt.groups()
    assert {(c,k,raw[0][-1]):len(raw)for k,V in G.items()for c,raw in V.items()}==T
    assert len(G)==105
    report=dict(topologies=len(G),groups=len(T),rows=sum(T.values()),colours={})
    for c in range(3):
        rows=jt.load(c)
        for key,v in rows.items():
            assert v['count']==T.pop((c,key,v['id']))
            assert all(a['rays'] and not a['unregulated'] for a in v['audit'])
            assert len(v['audit'])==len(v['forest'])
            assert all(-5<=int(i)<=1 or not jt.sy.sympify(w) for i,w in v['b'].items())
            if v['method'].startswith('Ratio'):
                assert all(3 in order for order in v['forest'])
            if v['method'].startswith('BothFractions'):
                assert all(3 in order and key[1][0]+7 in order for order in v['forest'])
            if 'ParentFraction' in v['method']:
                assert 9 in v['forest'][0]
        if complete:
            D=json.loads(jt.path(c).read_text(encoding='utf8'))
            assert D['complete'] and D['total']==jt.sumrows(D['rows'])
            assert D["powers"]==list(range(-5,2))
            for i,z in zip(D["powers"],D['total']['epsilon']):
                q=jt.sy.sympify(z)
                assert not q.free_symbols and not q.has(jt.sy.Float,jt.sy.I)
                r=sum(jt.sy.sympify(v['b'].get(str(i),'0'))for v in rows.values())
                assert not jt.sy.expand(q-(-1 if i%2 else 1)*r)
            report['colours'][jt.LABELS[c]]=dict(
                groups=len(rows),rows=D['total']['count'],
                audited_rays=sum(a['rays'] for v in rows.values()for a in v['audit']),
                unregulated=0,sha256=sha256(jt.path(c).read_bytes()).hexdigest())
    if complete:
        assert not T
    print("independent source",289-len(T),23410-sum(T.values()),flush=True)
    return report


def rational(D,E,x):
    F=[sum(c*prod(t**m for t,m in zip(x,h)if m)for h,c in f)for f in Set(D).keys]
    T=prod(t**int(D[k][0,0]) for k,t in zip(Set(D).keys,F))
    R=sum((v*prod(t**m for t,m in zip(F,p) if m) for p,v in E.items()),Rat([]))
    return T,R


def chart():
    x=tuple(Q(2*i+3,i+5) for i in range(12))
    for T,p,J,ab in [(jt.Star,(1,2),(14,),(2,3)),(jt.FractionChart,(1,4),(6,),(2,3)),
                     (jt.ShiftedStar,(1,2),(6,14),(0,8)), (jt.FractionChart,(2,4),(6,),(1,9)),
                     (jt.ShiftedFraction,(2,4),(6,14),(1,9)), (jt.RatioFraction,(1,4),(6,),(0,8))]:
        R=T((13,15),p,J)
        D,E=R.lean(R.expression(0))
        D2,E2=axis(D,E,ab,R.vars)
        a,b=ab
        y=list(x)
        y[a]=x[a]/(1+x[b])
        y[b]=x[a]*x[b]/(1+x[b])
        g,H=rational(D,E,y)
        f,F=rational(D2,E2,x)
        assert f==g and not (F-H*(x[a]/(1+x[b])**2))
    print("coordinate substitutions exact",flush=True)


def compression():
    from v20tree import fkey,ring,Mat
    y,r=ring().gens()[1:3]
    F=Set([fkey(q)for q in (y,r,y-r,y+r)])
    A={}
    for i in range(8):
        for j in range(9):
            for t in range(7):
                q,h=F.product([(y-r,i-4),(y+r,j-3),(r,t-2),(y,7-i-j-t)])
                A[h]=Mat([[i+j-4,t-2],[-i+3,j-t]])*q
    C=canonical(A,F.keys)
    assert len(C)<len(A)//3
    def value(V,a,b):
        x=[1,a,b]+[1]*9
        u=[sum(c*prod(v**n for v,n in zip(x,h)if n)for h,c in f) for f in F.keys]
        return sum((v*prod(w**m for w,m in zip(u,k)if m)for k,v in V.items()),Mat(2,2))
    for a in range(1,26):
        assert value(A,Q(a),Q(27))==value(C,Q(a),Q(27))
    print('signed homogeneous compression',len(A),len(C),flush=True)


def recurrence():
    key=((13,15),(0,),(5,7))
    R=jt.Star(*key)
    D,E=R.lean(R.expression(0))
    order=R.paths(D)[0][1]
    Z=jt.mzv(7)
    C=Z.base
    A=jt.vectors(E,7)
    for i,j in enumerate(order):
        L=jt.Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        T=fast(A,L)
        assert T==jt.forward(A,L)
        A=compact2(T,D)
        if A!=T:
            x=tuple(Q(i+3,5) for i in range(12))
            vals=[sum(c*prod(t**n for t,n in zip(x,h)if n)for h,c in f) for f in Set(D).keys]
            def at(tab):
                terms=[v*prod(u**n for u,n in zip(vals,p) if n) for p,v in tab.items()]
                return sum(terms[1:],terms[0])
            assert at(A)==at(T)
    print("root recurrence and homogeneous compression",flush=True)


def comparison():
    key=((13,15),(0,),())
    data={0:jt.cases(0)[key]}
    checkeq(jt.raw_ray(key,data)[0],jt.load(0)[key])
    expected={jt.rowkey(v):v for v in json.loads((jt.results/'v20jaf_fraction.json').read_text(encoding='utf8'))["rows"]}
    for p,J,kind in [((2,4),(13,),jt.ParentFraction), ((2,4),(13,),jt.ShiftParentFraction),
                     ((1,4),(12,),jt.BothFractions)]:
        key=((13,15),p,J)
        checkeq(jt.solve(key,{4:jt.cases(4)[key]},kind=kind)[4],expected[key])
        print('FAf exact',p,J,kind.__name__,flush=True)
    print("original Schwinger and FAf checks",flush=True)


if __name__=='__main__':
    jt.ctx.cap=max(jt.ctx.cap,14)
    done='--partial'not in sys.argv
    report=table(done)
    chart()
    compression()
    recurrence()
    comparison()
    if done:
        report.update(sign_and_sum=True,coordinate_examples=6,compression_terms=[504,22],
                      recurrence=True,original_schwinger=True,FAf_charts=3)
        (jt.results/'v20jthirteen_check.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
