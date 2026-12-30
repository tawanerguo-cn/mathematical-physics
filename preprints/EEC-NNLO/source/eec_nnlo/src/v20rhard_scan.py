"""Ordinary-region support scan on the ledger's 497 connected RR blocks."""
from v20rhard import *
from v20jetr import factors_key
def cacheclear():
    for f in (factors_key,pp,deg,split,reduce1):f.cache_clear()
def pack(v,c,gauge,chartname):
    return dict(kind=['MZV','Euler','general'][v[0]]if v else 'unresolved',cost=v[1]if v else None,
                roots=v[2]if v else None,order=v[3]if v else None,nonunit=v[4]if v else None,
                gauge=gauge,chart=chartname,stops=dict(c))
def key(v):
    return (['MZV','Euler','general','unresolved'].index(v['kind']),v['cost']or 100000)
def test(e,gauges=(4,3,2)):
    best=None
    for g in gauges:
        d=chart(e,g)
        v,c=fullorder(d['polys'],d['active'])
        row=pack(v,c,g,'scaled')
        if not best or key(row)<key(best):best=row
        if v and v[0]==0:break
    return best
def run():
    L=connected();S={};rows={};tim=time.monotonic()
    path=results/'v20rhard_scan.json'
    for i,q in L.items():
        e=q['masks']
        if 3 in e:p={'kind':'scaleless'}
        else:
            h=compressed(e)
            if h not in S:
                S[h]=test(e)
                if len(S)%18==0:
                    print('class',len(S),Counter(v['kind']for v in S.values()),round(time.monotonic()-tim,2),flush=True)
                    cacheclear();gc.collect()
            p=S[h]
        rows[str(i)]={**q,**p}
    summary={k:dict(groups=sum(1 for v in rows.values()if v['kind']==k),records=sum(v['count']for v in rows.values()if v['kind']==k))for k in sorted(set(q['kind']for q in rows.values()))}
    print(summary,flush=True)
    path.write_text(json.dumps(dict(scope='Taylor coefficients in the ordinary x->0 region at fixed b, all powers n',
                   method='singleton Dirichlet, scale all parameters by R and extract common H; 3 energy gauges',
                   caps=dict(max_roots=6,max_support=16),summary=summary,rows=rows),indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
