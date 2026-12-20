"""Independent accounting of the 18,678 cycle entries of RR, m=3, n=0."""
import hashlib,json
from collections import Counter,defaultdict
from pathlib import Path
import sympy as sy
from v20rfringjob import results,entries,basis,chosen,select,merged_ids
from v20rfcycles import data
from v20input import colors
def unpack(y):
    return {int(i):sy.sympify(v)for i,v in y.items()if int(i)<=0 and sy.sympify(v)!=0}
def add(items):
    B=defaultdict(int)
    for u,q in items:
        for k,v in q.items():B[k]+=u*v
    return {k:sy.expand(q)for k,q in sorted(B.items())if sy.expand(q)!=0}
def encode(y):
    return {str(i):str(v)for i,v in y.items()}
def merge(strict=True):
    sha={}
    def load(stem):
        path=results/f'v20{stem}.json'
        b=path.read_bytes()
        sha[path.name]=hashlib.sha256(b).hexdigest()
        return json.loads(b)
    def pivot(idx,c):
        name=f'rfring_{idx}_{c}'
        if not (results/f'v20{name}.json').exists():return
        d=load(name)
        assert d['id']==idx and d['c']==c
        assert d['rows']==sum(len(select(i,c)[3])for i in merged_ids(idx,c))
        if 'b'not in d:return
        required={str((J,sec)) for I,J,sec,w in chosen(idx,c)}
        assert required==set(d['phases']), (idx,c,required,list(d['phases']))
        B=[];A=[]
        for t in d['phases'].values():
            assert t['done']
            if t.get('potential'):assert 'correction'in t and 'div'in t
            A.append((1,unpack(t.get('div',{}))))
            B.append((1,unpack(t['raw'])))
            B.append((1,unpack(t.get('correction',{}))))
            assert add(B[-2:])==unpack(t['b'])
        assert not add(A)
        assert add(B)==unpack(d['b'])
        return add(B)
    led=load('rfour_coverage')['owners']['cycles']
    totals=Counter({int(k):v for k,v in led.items()})
    R=load('rfeuler');assert R['complete']
    box=load('rfbox')
    records=[];byc=Counter();groups=defaultdict(list)
    missing=set()
    def keep(i,c,n,kind,v):
        if v is not None:
            byc[c]+=n
            groups[c].append((1,v))
        records.append(dict(index=i,color=c,count=n,kind=kind,b=None if v is None else encode(v)))
    sizes=Counter()
    for (I,p,J,c),rows in data().items():
        i=rows[0][-1];sizes[c]+=len(rows)
        assert all(a[-1]==i for a in rows)
        if len(p)==4:
            assert i in (200,217)and c<3 and len(rows)*3==box['source_rows'][str(i)]
            q=sy.Rational(box['color_ratio'][c])
            v=add([(q,unpack(box['full'][str(len(I))]))])
            keep(i,c,len(rows),'rectangle',v)
    assert totals==sizes and sum(sizes.values())==18678
    chart=defaultdict(set)
    for i,c in entries():
        chart[(164172 if i in (164,172)else i)].add(c)
    for i,cols in sorted(chart.items()):
        M={c:{c:1}for c in cols}if i==164172 else basis(i)
        assert set(M)==cols
        need=sorted(set(k for m in M.values()for k in m))
        values={k:pivot(i,k)for k in need}
        for k,v in values.items():
            if v is None:missing.add((i,k))
        for c in sorted(cols):
            ids=merged_ids(i,c)
            n=sum(len(select(h,c)[3])for h in ids)
            h=[(sy.Rational(str(w)),values[k])for k,w in M[c].items()]
            for idx in ids:
                if str(idx)in R['b']:h.append((1,unpack(R['b'][str(idx)][str(c)])))
            keep(i,c,n,'chain',None if any(q is None for w,q in h)else add(h))
    assert sum(r['count']for r in records)==18678
    assert not (byc-totals)
    B={}
    for k,c in enumerate(colors):
        if totals[k]!=byc[k]:continue
        B[str(k)]=encode(add(groups[k]))
    if strict:assert byc==totals and not missing,missing
    tbl=dict(N=1,power=0,scheme='RR, z^3b, b=-epsilon. K units, includes rectangle and Euler descendants once.',
             complete=not missing,colors=colors,total_counts=dict(totals),counts=dict(byc),
             records=sum(byc.values()),b=B,units=records,sha256=sha,missing=sorted(missing))
    return tbl
def save():
    d=merge()
    path=results/'v20rfcycle_answer.json'
    path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print(d['records'],len(d['b']),len(d['sha256']))
if __name__=='__main__':save()
