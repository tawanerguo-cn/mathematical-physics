"""Repack lower sectors into maximal observed denominator families only."""
from v16group import *
from itertools import combinations
def routes(shapes):
    routes=defaultdict(set)
    for a in sorted(shapes,key=lambda f:(-len(f),f)):
        if a in routes:continue
        for k in range(2,len(a)+1):
            for sub in set(combinations(a,k)):
                s,j=canonical(sub)
                # inverse sends canonical subset to a subset of a
                m=maps5[j][0]
                inv=next(t for t,(f,g)in enumerate(maps5) if all(f[m[y]]==y for y in sub))
                extra=tuple((Counter(a)-Counter(sub)).elements())
                assert sorted(den(s,maps5[inv][0])+extra)==list(a)
                routes[s].add((a,inv,extra))
    return routes
# The 31 independent full denominators force these charts. Three
# additional original parents suffice to cover all maximal pinches.
extension={(3,7,12,13,15,23),(3,5,10,12,15,15),(3,5,10,19,21,23)}
def select(shapes):
    return {e for e in shapes if len(e)==6}|extension
def witness(shapes):
    candidates={canonical(tuple(r['masks']))[0]for r in json.loads((root/'results/v16all.json').read_text())}
    picks=select(shapes)
    assert picks<=candidates
    d=routes(picks)
    assert shapes<=set(d)
    f=routes(shapes)
    extra=sorted(e for e in shapes if len(e)<6 and any(a==e for a,j,x in f[e]))
    covers={e:set() for e in extra}
    for a in candidates:
        for sub in combinations(a,5):
            e=canonical(sub)[0]
            if e in covers:covers[e].add(a)
    assert len(extra)==5
    assert all(not (a&b) for a,b in combinations([covers[extra[i]]for i in [0,1,2]],2))
    return [(e,sorted(v))for e,v in covers.items()]
def cover(tab):
    d=routes(select(set(e for c,k,e in tab)))
    out=defaultdict(zero)
    for (c,k,e),p in sorted(tab.items(),key=lambda z:(-len(z[0][2]),z[0])):
        a,j,x=min(d[e],key=lambda t:((c,k,t[0]) not in out,prod(len(mass[m])for m in t[2]),len(t[2]),t))
        out[c,k,a]+=p.compose(*maps5[j][1])*prod(mass[m] for m in x)
    return {key:p for key,p in out.items()if p}
def parents(measured=True):
    tab=cover({(c,k,e):p for c,k,e,p in blocks(False)})
    if measured:tab=anchor(tab)
    for (c,k,e),p in sorted(tab.items()):yield c,k,e,p
def run():
    d=cover({(c,k,e):p for c,k,e,p in blocks(False)})
    a=anchor(d)
    print(stats(d),stats(a),flush=True)
    summary=dict(witness=witness({e for c,k,e,p in blocks(False)}),raw=stats(d),measured=stats(a),parents=sorted(set(e for c,k,e in d)),measured_shapes=sorted(set(e for c,k,e in a)))
    from v16group_check import mod_eval,np
    v=json.loads((root/'results/v16group_check.json').read_text())
    for measured,tab in [(False,d),(True,a)]:
        ans=mod_eval(((c,k,e,p)for (c,k,e),p in tab.items()),np.array(v['samples']),measured)
        assert np.array_equal(ans,np.array(v['symmetrized']))
    (root/'results/v16group_cover.json').write_text(json.dumps(summary,separators=(',',':'))+'\n')
if __name__=='__main__':run()
