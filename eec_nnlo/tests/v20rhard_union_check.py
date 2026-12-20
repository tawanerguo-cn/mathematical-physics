"""Check disjointness, hash references, counts, relabeling and low-cost direct controls."""
from v20rhard_union import *
from v20rhard_eval import data
from v20rhard_shared import Common
from v20rhard_adjacent import Adjacent
from v20rhard_nested import substitute
from v20rhard_check import verify_order
def verify_branch(e,scheme,gauge):
    p=scheme['plan'];order=tuple(p['order'])
    assert len(order)+scheme['explicit']<=8
    if 'pair'in p:
        O=Adjacent(e,tuple(p['pair']),p['endpoint'],gauge)
        support=O.support;tag='adjacent'
    elif 'endpoint'in p:
        O=Common(e,p['endpoint'],gauge)
        support=O.C['polys'];tag='common'
    elif p.get('P'):
        O=Folded(e,tuple(p['P']),gauge)
        support=O.F['polys'];tag='folded'
        assert O.fused==scheme['fused']
    else:
        O=Ordinary(e,gauge)
        support=O.C['polys'];tag='direct'
    if 'nested'in p:
        D,_=substitute(O.D,{},(tuple(p['nested']),))
        support=frozenset(k for k in D if len(k)>1)
        tag='nested'
    m,h=verify_order(support,O.active,order)
    if 'cost'in p:assert prod(m)==p['cost']
    return tag,h
def check_controls():
    E=extras();U=clusters()
    groups=sorted(set((x['owner'],x['topology'])for x in E.values()))
    controls=[]
    for owner,top in groups:
        k=min((k for k,v in U.items()if v['owner']==owner and v['topology']==top),
              key=lambda k:sum(E[i]['count']for i in U[k]['members']))
        controls.append(k)
    targets={i:k for k in controls for i in U[k]['members']}
    H=defaultdict(lambda:defaultdict(lambda:defaultdict(int)))
    for i,e,L in data(targets):
        for c in set(q[0]for q in L):
            try:y=solve(i,e,L,0,c,gauge=2,full=True)
            except NotImplementedError:y=solve(i,e,L,0,c,gauge=4)
            for j,t in y['b'].items():H[targets[i]][str(c)][j]+=sy.sympify(t)
    for k in controls:
        T=json.loads(extra_path(k).read_bytes())['b']
        for c in set(T)|set(H[k]):checkeq({'b':T.get(c,{})},{'b':H[k].get(c,{})})
    return dict(keys=controls,groups=sorted(targets))
def check_parts(ext_only=False):
    ext=json.loads((results/'v20rhard_extra_total.json').read_bytes())
    tables=[ext];records={};key={}
    if not ext_only:
        t=json.loads((results/'v20rhard_all.json').read_bytes())
        for f,h in t['inputs'].items():assert sha256((results/f).read_bytes()).hexdigest()==h
        tables.append(json.loads((results/'v20rhard_total.json').read_bytes()))
        assert t['b']==collect(tables)['b']
    symbolic=[];n=0;types=Counter();letters=0
    for T in tables:
        parts=[]
        for h in T['batches']:
            x=(results/h['file']).read_bytes()
            assert sha256(x).hexdigest()==h['sha256']
            z=json.loads(x);parts.append(z)
            for q in z['members']:
                i=q['i'];assert i not in records
                records[i]=q
                e1=permute(q['e'],q['p']);assert sorted(q['p'][:2])==[0,1]and sorted(q['p'][2:])==[2,3,4]
                for m,j in zip(positions(tuple(q['p'])),EDGES):
                    assert tuple(sorted(q['p'][a]for a in EDGES[m]))==j
                tag=compressed(e1)
                ident=h['file']
                if ident in key:assert key[ident]==tag
                else:key[ident]=tag
            for scheme in z['branches']:
                kind,h0=verify_branch(e1,scheme,z['gauge'])
                types[kind]+=1;letters+=h0
        assert T['b']==collect(parts)['b']
        n+=len(parts);symbolic.extend(parts)
    if ext_only:assert set(records)==set(extras())
    else:assert set(records)==set(range(166,630))
    count=Counter();used=Counter()
    for i,e,L in data(records):
        m=records[i];assert tuple(m['e'])==e and 3 not in e
        assert m['count']==dict(Counter(str(q[0])for q in L))
        assert m['used']==dict(Counter(str(q[0])for q in L if q[2][0]=='0'))
        count.update(m['count']);used.update(m['used'])
    if not ext_only:
        assert dict(count)==t['input_records']and dict(used)==t['m01_zero_records']
        assert t['b']==collect(symbolic)['b']
    return dict(groups=len(records),batches=n,input_rows=sum(count.values()),m01_free=sum(used.values()),
                branches=dict(types),unit_letters=letters)
if __name__=='__main__':
    ext_only='--extra'in sys.argv
    summary=check_parts(ext_only);q=check_controls();print(summary,q)
    if not ext_only:
        refs={p:sha256((results/p).read_bytes()).hexdigest()for p in ('v20rhard_all.json','v20_RR.jsonl.gz')}
        save(results/'v20rhard_all_check.json',dict(**summary,references=refs,extra_independent_controls=q))
