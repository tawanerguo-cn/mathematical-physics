"""Combine the disjoint 365, 85 and 14 ordinary-region tables."""
from v20rhard_total import *
from v20rhard_extra import extras,clusters,extra_path,getplan
from v20rhard_finish import save
def write_total(p,obj):
    tmp=p.with_suffix('.part')
    tmp.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    os.replace(tmp,p)
def collect(T):
    z={str(i):defaultdict(int)for i in range(len(color_names))}
    for r in T:
        for c,G in r['b'].items():
            for j,v in G.items():z[c][int(j)]+=sy.sympify(v)
    S={c:{str(j):str(sy.expand(v))for j,v in sorted(U.items())if sy.expand(v)}for c,U in z.items()}
    dec={c:{j:str(sy.N(sy.sympify(y),45))for j,y in Y.items()}for c,Y in S.items()}
    return dict(b=S,decimal=dec)
def summarize_extra():
    E=extras();U=clusters();T=[];B=[];seen={};counts=Counter();used=Counter()
    for k,o in sorted(U.items()):
        p=extra_path(k)
        raw=p.read_bytes();t=json.loads(raw)
        assert t['owner']==o['owner']and t['topology']==o['topology']and t['key']==k
        assert [h['i']for h in t['members']]==sorted(o['members'])
        for m in t['members']:
            i=m['i']
            assert i not in seen and tuple(m['e'])==E[i]['e'] and sum(m['count'].values())==E[i]['count']
            seen[i]=k
            counts.update(m['count']);used.update(m['used'])
        T.append(t);B.append(dict(key=k,members=[m['i']for m in t['members']],file=p.name,sha256=sha256(raw).hexdigest()))
    assert set(seen)==set(E)
    partitions={name:dict(groups=sum(len(t['members'])for t in T if t['topology']==name),
                          **collect(t for t in T if t['topology']==name))for name in sorted(set(t['topology']for t in T))}
    ans=dict(scope='99 ordinary x^0 groups excluded from v20rhard_total. No G3 or explicit angular factors.',
             colors=list(color_names),input_records=dict(counts),m01_zero_records=dict(used),groups=len(E),
             by_topology=partitions,batches=B,**collect(T))
    write_total(results/'v20rhard_extra_total.json',ans)
    return ans
def union():
    connected0=aggregate(True)
    write_total(results/'v20rhard_total.json',connected0)
    ext=summarize_extra()
    groups={i for part in [connected0,ext]for batch in part['batches']for i in batch['members']}
    assert len(groups)==464 and groups.isdisjoint(connected0['scaleless'])
    assert groups==set(range(166,630))
    refs={f:sha256((results/f).read_bytes()).hexdigest()for f in ('v20rhard_total.json','v20rhard_extra_total.json')}
    counts=Counter(connected0['input_records'])+Counter(ext['input_records'])
    used=Counter(connected0['m01_zero_records'])+Counter(ext['m01_zero_records'])
    res=dict(scope='All 464 mask-3-free RR groups, ordinary x^0 coefficient of Q. b=-epsilon. No G3 or explicit angular factors.',
             groups=len(groups),input_records=dict(counts),m01_zero_records=dict(used),colors=list(color_names),
             inputs=refs,**collect((connected0,ext)))
    write_total(results/'v20rhard_all.json',res)
    print(json.dumps(res['b'],indent=1))
    return res
if __name__=='__main__':
    if '--extra'in sys.argv:print(summarize_extra()['b'])
    else:union()
