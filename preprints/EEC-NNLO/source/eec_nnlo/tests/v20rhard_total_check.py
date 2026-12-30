"""Checks on orbit grouping, simultaneous colours, and b-solver minimisation."""
from v20rhard_total import *
from v20rhard_shared import candidates,compute_common
def baseline(keys):
    ids=sorted(h for k in keys for h in orbits()[k]['members'])
    records=defaultdict(lambda:defaultdict(lambda:defaultdict(int)))
    index={h:k for k in keys for h in orbits()[k]['members']}
    for r in stream(ids):
        for t,v in r['b'].items():records[index[r['i']]][str(r['c'])][t]+=sy.sympify(v)
    for k in keys:
        T=json.loads(path(k).read_text(encoding='utf8'))['b']
        H=records[k]
        for c in set(T)|set(H):checkeq({'b':T.get(c,{})},{'b':H.get(c,{})})
    return ids
def pole_check():
    cases=0
    for n in (1,2,3,6):
        for nc in (1,3):
            N=7;cap=(N+1)*nc
            W=Mat([[int(i<=j)-2*int(i==j)for j in range(n)]for i in range(n)])
            Y=Mat([[Q(1+i+2*j,1+j)for j in range(n)]for i in range(cap)])
            for m in (-5,-1,3):
                sol=inverse_b(W,m,nc,N)
                G=sum((A*Y if U is None else A*Y*U for A,U in sol),zero(cap,n))
                B=jump(nc,cap)
                assert G*m+B*G*W==B*Y
                cases+=1
    return cases
def run0():
    print('pole check',pole_check(),flush=True)
    P=orbits()
    print('common',[(k,v['cost'],[r['cost']for r in candidates(k)])for k,v in P.items()if candidates(k)],flush=True)
    ids=baseline([178,293])
    print('single baseline',ids,flush=True)
    test=[293,178,445]
    R,I=prepare(test+[398,481])
    for k in (398,481):
        A=compute_common(k,R[k],I[k])
        assert A['b']==json.loads(path(k).read_bytes())['b']
        print('common identities',k,flush=True)
    for k in test:
        A=compute(k,R[k],I[k]);Z=json.loads(path(k).read_text(encoding='utf8'))
        assert A['b']==Z['b'],(k,A,Z)
    print('minpoly vs standard',test,flush=True)
def final():
    obj=aggregate(True);raw=(results/'v20rhard_total.json').read_bytes()
    assert json.loads(raw)==obj
    # Verify every per-colour count from the original records.
    counts={q['i']:q for t in obj['batches']for q in json.loads((results/t['file']).read_bytes())['members']}
    for i,e,L in data(counts):
        row=counts[i]
        assert tuple(row['e'])==e
        assert row['count']==dict(Counter(str(q[0])for q in L))
        assert row['used']==dict(Counter(str(q[0])for q in L if q[2][0]=='0'))
        p=tuple(row['p'])
        for m,j in zip(positions(p),EDGES):
            assert tuple(sorted(p[l]for l in EDGES[m]))==j
    sample=json.loads((results/'v20rhard_samples.json').read_bytes())
    table=json.loads(path(510).read_bytes())
    assert [q['i']for q in table['members']]==[510]
    for r in sample['rows']:
        if r['i']==510:checkeq(r,{'b':table['b'][str(r['c'])]})
    cases=pole_check()
    ids=baseline([178,293])
    test=[293,178,445]
    R,I=prepare(test+[398,481])
    for k in (398,481):
        A=compute_common(k,R[k],I[k])
        assert A['b']==json.loads(path(k).read_bytes())['b']
    for k in test:
        A=compute(k,R[k],I[k]);Z=json.loads(path(k).read_text(encoding='utf8'))
        assert A['b']==Z['b']
    out=dict(total_sha256=sha256(raw).hexdigest(),checked_original_groups=len(counts),
             sample_510_all_colours=True,unbatched_groups=ids,repeat_batches=test,
             inverse_matrix_tests=cases,common_mass_comparisons=[398,481])
    (results/'v20rhard_total_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(out)
if __name__=='__main__':
    if '--final'in sys.argv:final()
    else:run0()
