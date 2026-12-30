"""Recheck the all-order RV branch certificates without the pivot or integration-order search."""
from v20rmvglobal_short import *
from v20rmvglobal import audit as newton
from v20r00_atlas import audit as raychart
from v20r00_chart import groups
import v20rmv_linear as hard
from hashlib import sha256
import gzip

def data(name):return json.loads((results/f'v20{name}.json').read_text(encoding='utf8'))
def ids(k,l):return set((g,i)for g,i,m,n,*_ in lanes()if m==k and n==l)
def rational_flags_00(r):
    F=hard.k0(tuple(r['E']),tuple(r['N']),(),r['pivot'])
    assert tuple(r['polys'])==F
    path=r['order'];out=[]
    leadorder=[hard.names.index(k)for k in path]
    assert all(abs(min((tuple(m[k]for k in leadorder),c)for m,c in hard.cache[t].terms())[1])==1 for t in F)
    for i,x in enumerate(path):
        j=hard.names.index(x);rem=tuple(hard.names.index(y)for y in path[i+1:])
        roots0=[]
        for s in F:
            d,b=hard.parts(s,j)
            assert d is not None
            if b is None or not d:continue
            q=d+b if j<3 else b
            if not q:continue
            def lc(p):return min((tuple(int(m[k])for k in rem),c)for m,c in p.terms())[1]
            roots0.append(str(-lc(d)/lc(q)))
        F=hard.step(F,j)
        assert F is not None and set(roots0)<=roots
        out.append([x,sorted(set(roots0))])
    assert not F
    return out
def hardcheck():
    atlas=data('r00_atlas')
    covered=set();extra=[];tags=Counter()
    for i,((N,E),v)in enumerate(groups().items()):
        r=atlas['groups'][i]
        assert tuple(r['N'])==N and tuple(r['E'])==E and [tuple(q)for q in r['ids']]==v
        if not r['plan']:continue
        _,_,p,x=r['plan']
        a=raychart(N,E,p,tuple(x))
        from v20r00_chart import setup
        _,M,_=setup(N,E,p)
        assert all(min((tuple(m[k]for k in x),c)for m,c in q.terms())[1]==1 for L in M for q,u in L)
        assert json.loads(json.dumps(a))==r['steps']
        for q in a:
            tags.update(str(-Q(z))for b in q['flags']for k,z in b)
        covered.update(g for g,*_ in v)
    for r in data('rmv_linear'):
        if r['I']or all(k[0]in covered for k in r['ids']):continue
        assert not covered.intersection(g for g,i in r['ids'])
        steps=rational_flags_00(r)
        tags.update(c for _,v in steps for c in v)
        extra.append(dict(N=r['N'],E=r['E'],ids=r['ids'],pivot=r['pivot'],steps=steps))
        covered.update(g for g,i in r['ids'])
    assert len(covered)==965 and covered=={g for g,i in ids(0,0)}and set(tags)<=roots
    return dict(covered=len(covered),atlas=atlas['covered'],additional=extra,letters=tags)
def fubini_sets(F,p):
    D={0:F}
    for mask,js in sorted(((int(k),t)for k,t in p['masks'].items())):
        candidates=[]
        for j in js:
            assert mask>>j&1
            W=D[mask^(1<<j)]
            assert max(cache[k].degrees()[j]for k in W)==1
            T=step(W,j,56)
            assert T is not None
            candidates.append(set(T))
        D[mask]=tuple(sorted(set.intersection(*candidates)))
    assert not D[p['S']]
    q=0
    for k,x in enumerate(p['path']):
        j=names.index(x)
        assert j in p['masks'][str(q|(1<<j))]
        q|=1<<j
    assert q==p['S']
    return D
def source(N,I,R,B,p):
    if p['method']=='full':
        assert p['pivot']in I and (not p['choice']or p['choice']in B)
        return physical(N,I,R,B,p['fix'],p['pivot'],p['choice'])['polys']
    if p['method']=='split':
        assert (N,I,R,B)==((0,1,3,7,15),(0,1,2,3),(),(5,6))
        return splitcore()
    assert p['method']=='fubini'and I==(0,1,2,3)and len(N)==5 and N[3:]==(7,15)and not R and 7 in B
    assert p['style']==0
    return chart(B,N,p['fix'],p['style'])
def softcheck():
    W=read('short')
    G=geometries()
    used=set();tags=Counter();count=Counter();narrow=Counter();skipped=[]
    for opts,families in G.items():
        N,I,R,B=opts
        y=physical(*opts)
        if y is None:
            count['scaleless_plane']+=1
            skipped.append([*opts,'plane'])
            continue
        V=newton(y)
        if V is None:
            count['scaleless_lineality']+=1
            skipped.append([*opts,'lineality'])
            continue
        r=W[count['geometries']]
        assert tuple(tuple(r[k])for k in ('N','I','R','B'))==opts
        assert tuple(tuple(y)for y in r['ids'])==tuple(families)
        count['geometries']+=1
        assert V and not r['bad']and all(g or ok for v,g,ok in V)
        assert len(V)==r['rays']and [v for v,g,ok in V if not g]==r['zero']
        p=r['plan']
        F=source(*opts,p)
        assert all(pos(t)for t in F)
        leadorder=tuple(names.index(k)for k in p['path'])
        assert all(min((tuple(m[k]for k in leadorder),c)for m,c in cache[t].terms())[1]==1 for t in F)
        assert sorted(p['path'])==list(names[:len(p['path'])])
        if p['method']=='fubini':D=fubini_sets(F,p)
        steps0=flags(F,p['path'],p['method'])
        assert json.loads(json.dumps(steps0))==p['steps']
        if p['method']=='fubini':
            q=0
            for U,j in pathsets(F,p['path'],'fubini'):
                assert U==D[q]
                q|=1<<j
        tags.update(c for z in steps0 for u,c in z['roots'])
        count[p['method']]+=1;count['zero']+=len(r['zero']);count['rays']+=len(V)
        if len(B)<3:
            assert len(p['path'])<=7
            used.update(families)
            narrow[p['method']]+=1;narrow['geometries']+=1
            narrow['rays']+=len(V);narrow['zero']+=len(r['zero'])
    assert used==ids(1,1)and len(used)==788
    assert len(W)==count['geometries']==537 and len(G)==655 and set(tags)<=roots
    return dict(covered=len(used),classes=count,at_most_two_external_propagators=narrow,letters=tags,scaleless=skipped)
def main():
    guard(880)
    D={'00':hardcheck(),'11':softcheck()}
    D['01']={'covered':len(ids(0,1)),'source':'v20r01.md'}
    D['10']={'covered':len(ids(1,0)),'source':'v20r10.md'}
    assert sum(r['covered']for r in D.values())==2418
    D['sources']={n:sha256((results/f'v20{n}.json').read_bytes()).hexdigest()
                  for n in ('rmvglobal_short','rmv_linear','r00_atlas','rmvsimple')}
    save('check',D)
    print(D['00']['letters'],D['11']['classes'],D['11']['letters'])
if __name__=='__main__':main()
