"""Collect disjoint homogeneous RR tables; never present a partial sum as complete."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
import ast,json,sys
from hashlib import sha256
from collections import Counter,defaultdict
import sympy as s
from v20input import colors,results,Q
from v20rffin_data import db,name,source,owned
from v20rfour import group_rows,generate,path


P=list(range(-7,1))


def digest(file):return sha256(file.read_bytes()).hexdigest()


def verify_input(N=1):
    from itertools import zip_longest
    def original():
        rows=defaultdict(list)
        stream=group_rows(N)if path(N).exists()else generate(N,groups={(15,),(15,15)})
        for I,J,T in stream:
            if I not in ((15,),(15,15)):continue
            for t in T:
                p=tuple(i for i,d in enumerate(t[3])if d<0)
                if owned(I,p):rows[I,p,J].append(t)
        return sorted(rows.items())
    rows=original()
    for a,b in zip_longest(source(N),rows):
        assert a==b,'cached input does not match original RR groups'
    return len(rows)


def read_tables(N=1,tags=('base','hybrid','tri','fix')):
    files={}
    out={}
    for tag in tags:
        f=results/f'v20rffin_{tag}_{N}.json'
        if not f.exists():continue
        table=json.loads(f.read_text(encoding='utf8'))
        files[f.name]=digest(f)
        for label,v in sorted(table.items()):
            k=ast.literal_eval(label)
            assert k not in out,k
            assert k==tuple(tuple(v[j])for j in ('I','p','J'))
            out[k]=v
    return out,files


def add(rows,scale=1):
    raw=defaultdict(list)
    for R in rows:
        for c,D in R.items():
            for i,u in D.items():
                f=s.sympify(u)
                assert not f.free_symbols and not f.atoms(s.Float)
                assert int(i)in P
                raw[int(c),int(i)].append(f)
    return [[s.expand(sum(raw[c,i],s.S.Zero)*scale)for i in P]for c in range(len(colors))]


def verify_relations(U,v,sums):
    if 'relations'not in v:return 0
    B=defaultdict(dict)
    for c,j,x,d,z in U:B[j,x,d][c]=z
    assert set(v['relations'])==set(v['counts'])
    count=0
    for col,r in v['relations'].items():
        c=int(col)
        if r=={col:'1'}:continue
        q={int(i):Q(t)for i,t in r.items()}
        assert all(w.get(c,0)==sum(t*w.get(i,0)for i,t in q.items())for w in B.values())
        for h in range(len(P)):
            answer=sum(s.Rational(str(t))*sums[i][h]for i,t in q.items())
            assert not s.expand(answer-sums[c][h])
        count+=1
    return count


def verify_parts(k,v,memo):
    if v['method']!='hybrid_by_color':return 0
    cols=sorted({int(c)for r in v['relations'].values()for c in r})
    assert set(t['col']for t in v['units'])==set(cols)
    count=0
    for c in cols:
        entry=memo[str((k,c))]
        rows=[r for r in v['units']if r['col']==c]
        assert entry['complete'] and len(rows)==len(entry['parts'])
        for a,b in zip(rows,entry['parts']):
            assert a['method']==entry['method']
            assert all(a[n]==b[n]for n in ('size','order','rays'))
            base=add([b['b']])[c]
            z=add([a['b']])
            for col in range(len(colors)):
                q=s.Rational(v['relations'].get(str(col),{}).get(str(c),'0'))
                assert not any(s.expand(w-u*q)for u,w in zip(base,z[col]))
            count+=1
    return count


def collect(N=1,check=False):
    A=db(N);T,files=read_tables(N)
    raw=verify_input(N)if check else sum(1 for _ in source(N))
    memo={}
    if check and any(v['method']=='hybrid_by_color'for v in T.values()):
        file=results/f'v20rffin_low_{N}.json'
        memo=json.loads(file.read_text(encoding='utf8'))
        files[file.name]=digest(file)
    assert set(T)<=set(A)
    missing=sorted(set(A)-set(T))
    stats=Counter();method=Counter();edges=Counter();rank=0;parts=0
    for k,v in T.items():
        orig=A[k][1]
        assert {str(c):n for c,n in orig.items()}==v['counts']
        assert set(v['b'])==set(v['counts'])
        stats.update(orig)
        method[v['method']]+=1
        edges[len(k[1])]+=sum(orig.values())
        if check:
            sums=add([v['b']])
            assert add(row['b']for row in v['units'])==sums
            rank+=verify_relations(A[k][0],v,sums)
            parts+=verify_parts(k,v,memo)
    rows=add(v['b']for v in T.values())
    complete=not missing
    ans=dict(scope='RR four-parton cluster. I=15 or (15,15), excluding p=034,124,0123. Open-angle coefficient z^(N-1+3b).',
             N=N,variable='b',powers=P,colors=colors,normalization='spectrum = K / 16',
             complete=complete,input_groups_before_symmetry=raw,groups=len(T),records=sum(stats.values()),
             counts=[stats[c]for c in range(len(colors))],method=method,files=files,
             rows_by_negative_edge_count=edges,checked_relations=rank,checked_single_color_parts=parts,
             input_sha256=digest(name(N)),missing=missing,checked=check)
    ans['K'if complete else 'K_partial']=[[str(u)for u in w]for w in rows]
    ans['spectrum'if complete else 'spectrum_partial']=[[str(s.expand(u/16))for u in w]for w in rows]
    if complete and N==1:
        assert len(T)==193 and sum(stats.values())==164055
    target=results/f'v20rffin_{""if complete else "partial_"}{N}.json'
    tmp=target.with_suffix('.new')
    tmp.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    tmp.replace(target)
    print('done',len(T),'records',sum(stats.values()),'missing',len(missing),'complete',complete)
    for ch,q in zip(colors,rows):print(ch,[float(s.N(t))for t in q])
    return ans


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--check',action='store_true')
    p.add_argument('--N',type=int,default=1)
    args=p.parse_args()
    collect(args.N,args.check)
