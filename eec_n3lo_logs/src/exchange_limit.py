"""Classification of the I+Y cuts and spectral endpoint checks, section 141."""
import argparse
from collections import Counter
from functools import lru_cache
from pathlib import Path
from common import RESULTS, read_result, save_result, digest
from m10_routes import classes


def route(g):
    rods = g['roles']
    z = rods.index(200)
    B = rods[(g['boundary'] & -g['boundary']).bit_length()-1]
    A = 86 - B
    assert {A,B} == {42,44}
    def name(i):
        return 'A' if rods[i] == A else 'B' if rods[i] == B else 'N'
    pairs = [(a,b) for a,b,d in g['edges'] if d == 2 and a and b]
    def adj(i):
        return [a+b-i for a,b in pairs if i in (a,b)]
    branch = adj(1)
    if branch:
        assert len(branch) == 2
        pairs = [e for e in pairs if 1 not in e]+[tuple(branch)]
    yn = adj(z)
    Y = {name(k): k for k in yn}
    assert len(Y) == 3
    (ex,) = [e for e in pairs if z not in e]
    I = {name(k):k for k in ex}
    assert len(I)==2
    source = g['source']
    w = 'D' if source == 'D' else 'I' if source == 'W-I' else name(sum(branch)-z)
    if w=='I':
        assert set(branch)==set(ex)
    elif w!='D':
        assert z in branch
    assert all((rods[i]-60)%16 in (1,8,9) for t in (I,Y) for k,i in t.items() if k=='N')
    if w=='D':
        (line,) = set(name(j) for i,j,d in g['edges'] if i==1 and rods[j] in (42,44))
        assert line=='A'
    return w, Y, I, z


def check(m,info):
    w,Y,I,z=info
    side=lambda i:m>>i&1
    assert side(0)!=side(1)
    gaps = ''.join(k for k in 'AB' if k in I and side(I[k])!=side(Y[k]))
    why = []
    if gaps and (w!='I' or 'N' in I or len(gaps)==2):
        why.append('I')
    if w=='D' and side(1)!=side(Y['A']):
        why.append('D')
    if w=='N' and side(1)!=side(z):
        assert side(1)==side(Y['N'])
        why.append('N')
    return ''.join(why) or '-'


def layout(g,info):
    w,Y,I,z=info
    name={z:'Z',1:'D' if w=='D' else 'W'}
    for c,r in (('Y',Y),('I',I)):
        for k,v in r.items():
            name[v]=k+c
    soft=tuple(sorted((*sorted((name[i],name[j])),i,j)
                      for i,j,d in g['edges'] if i and j and d==2))
    groups=[]
    rods=g['roles']
    for k in 'AB':
        leaves={Y[k]}
        if k in I:
            leaves.add(I[k])
        if k=='A' and w=='D':
            leaves.add(1)
        ends={i:[] for i in leaves}
        for i,j,d in g['edges']:
            if i in ends and d==1:
                ends[i].append(j)
            if j in ends and d==1:
                ends[j].append(i)
        for i,nbs in ends.items():
            assert len(nbs)==2
        for sign in (1,0):
            hist=[]
            for i,nbs in ends.items():
                if any(j not in leaves and bool(rods[j]>=18)==bool(sign) for j in nbs):
                    hist=[i]
                    break
            assert hist
            while True:
                js=[j for j in ends[hist[-1]] if j in leaves and j not in hist]
                if not js:break
                hist+=js
            assert set(hist)==leaves
            if sign:
                present=[i for i in hist if i!=1]
                assert present==sorted(present)

                groups.append(tuple((i,name[i]) for i in hist))
            else:
                assert tuple(reversed(hist))==tuple(i for i,s in groups[-1])
    return soft,tuple(groups)


@lru_cache(None)
def fold(plan,m):
    soft,groups=plan
    side=lambda i:m>>i&1
    blocks=[]
    for seq in groups:
        word=[side(i)for i,s in seq]
        assert word==sorted(word,reverse=True)
        for sig in (1,0):
            block=tuple(s for i,s in (seq if sig else seq[::-1]) if side(i)==sig)
            if block:blocks.append(block)
    return (tuple(sorted((a,b,side(i)^side(j)) for a,b,i,j in soft)),
            tuple(sorted(blocks)))


def key_for(g,info,m):
    return fold(layout(g,info),m)


def anchors(key):
    edges,blocks=key
    node={i for a,b,k in edges for i in (a,b)}
    reachable={i:{i} for i in node}
    for a,b,k in edges:
        if k:continue
        union=reachable[a]|reachable[b]
        for h in union:
            reachable[h]=union
    def labels(i):
        return {a[0] for a in reachable[i] if a[0] in 'ABN'}
    assert all(labels(i)for i in node)
    nlegs=ab=0
    for a,b,k in edges:
        if k:
            x,y=labels(a),labels(b)
            assert x.isdisjoint(y)
            if 'N'in x|y:
                assert (x|y)&{'A','B'}
                nlegs+=1
            else:
                assert x|y=={'A','B'}
                ab+=1
    assert nlegs+ab<=3
    return nlegs,ab


def compute(base=RESULTS):
    data=read_result('m10_routes.json.gz',base)
    counts=Counter()
    examples={}
    proof=Counter()
    for g in classes(data):
        if g['shape']!='I+Y':
            continue
        info=route(g)
        plan=layout(g,info)
        w,Y,I,z=info
        assert g['rule']==(1 if 'B' not in I else 4 if w=='I' else 3)
        covered={1,z,*Y.values(),*I.values()}
        assert g['boundary']==sum(1<<v for v in [Y['B']]+([I['B']] if 'B'in I else []))
        bits=sum(1<<v for v in covered)
        for typ in ('actual','extra'):
            for m,*_ in g[typ]:
                why=check(m,info)
                key=fold(plan,m&bits)
                label=(g['rule'],w,''.join(sorted(I)),typ,why)
                assert typ=='actual' or 'I'in why or 'N'in why
                if 'I'in why:
                    assert any(all(k in ('AI','BI','D') for k in group)
                               and ('AI'in group or 'BI'in group)for group in key[1])
                    if w=='I' and 'N' not in I:
                        assert ('AI',)in key[1] and ('BI',)in key[1]
                if 'D'in why:
                    assert 'I'in why
                counts[label]+=1
                proof[typ,key]+=1
                examples.setdefault(label,[g['index'],m])
    cert=[]
    signed=Counter()
    for (typ,key),freq in sorted(proof.items()):
        n,ab=anchors(key)
        signed[(typ,n,ab)]+=freq
        cert.append([typ,key,n,ab,freq])
    totals={t:sum(v for (typ,k),v in proof.items()if typ==t)for t in ('actual','extra')}
    assert totals==dict(actual=474552,extra=129870),totals
    return dict(totals=totals,keys_by_type=dict(Counter(t for t,k in proof)),
                counts=[[*k,n,examples[k]]for k,n in sorted(counts.items())],
                anchors=[[*label,count]for label,count in sorted(signed.items())],
                key_digest=digest(cert))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--check',action='store_true')
    ap.add_argument('--out',type=Path,default=RESULTS)
    args=ap.parse_args()
    item=compute()
    name='exchange_limit.json'
    if args.check:
        assert item==read_result(name,args.out)
    else:
        save_result(name,item,args.out)
    print(item['totals'],item['keys_by_type'],item['key_digest'])


if __name__=='__main__':
    main()
