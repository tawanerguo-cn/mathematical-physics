"""Manifest and symbolic sum over disjoint ordinary-region batches."""
from v20rhard_fast import *
from v20input import colors as color_names
def aggregate(complete=False):
    base,_=plans();o=orbits()
    table={};colcounts=Counter();used=Counter();meta=[]
    total=defaultdict(lambda:defaultdict(int));seconds=0
    for k in sorted(o):
        p=path(k)
        if not p.exists():continue
        raw=p.read_bytes();q=json.loads(raw)
        assert q['key']==k and q['seed']==o[k]['seed'] and q['gauge']==o[k]['gauge']
        assert [m['i']for m in q['members']]==sorted(o[k]['members'])
        for h in q['members']:
            assert h['i']not in table
            r=base[str(h['i'])]
            assert h['e']==r['masks'] and sum(h['count'].values())==r['count']
            assert permute(h['e'],h['p'])==o[k]['members'][h['i']][0]
            table[h['i']]=k
            colcounts.update(h['count']);used.update(h['used'])
        for c,A in q['b'].items():
            for a,v in A.items():total[int(c)][int(a)]+=sy.sympify(v)
        stats=[m for h in q['branches']for m in h['profile']]
        meta.append(dict(key=k,file=p.name,sha256=sha256(raw).hexdigest(),members=[h['i']for h in q['members']],
                      branches=len(q['branches']),maxrank=max((v[2]for v in stats),default=0),
                      maxkeys=max((v[3]for v in stats),default=0)))
        seconds+=q['seconds']
    zeros=[int(i)for i,r in base.items()if r['kind']=='scaleless']
    missing=sorted(set(map(int,base))-set(table)-set(zeros))
    covered=not missing
    if complete:assert covered,(len(table),missing)
    if covered:assert len(table)==365 and len(meta)==124 and len(zeros)==132 and sum(colcounts.values())==707488 and sum(used.values())==470988
    ans={str(c):{str(a):str(sy.expand(t))for a,t in sorted(total[c].items())if sy.expand(t)}for c in range(len(color_names))}
    def numeric(s):return str(sy.N(sy.sympify(s),45))
    dec={c:{k:numeric(s)for k,s in row.items()}for c,row in ans.items()}
    return dict(scope='m=1 ordinary x^0 coefficient of Q for the 497 connected RR groups. b=-epsilon. No G3 or explicit angular factors.',
                complete=covered,computed=len(table),scaleless=zeros,missing=missing,groups=len(table),orbits=len(meta),
                input_records=dict(colcounts),m01_zero_records=dict(used),
                colors=list(color_names),seconds=round(seconds,3),b=ans,decimal=dec,batches=meta)
if __name__=='__main__':
    obj=aggregate('--final'in sys.argv)
    print('covered',obj['computed'],'batches',obj['orbits'],'seconds',obj['seconds'],'missing',obj['missing'])
    if obj['complete']:
        print(json.dumps(obj['b'],indent=1))
        (results/'v20rhard_total.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
