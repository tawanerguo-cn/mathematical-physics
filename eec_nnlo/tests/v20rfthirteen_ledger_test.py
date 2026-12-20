"""Rebuild stored angular partial sums and colour relations from their checkpoints."""
from collections import defaultdict,Counter
import json
import sympy as sy
from v20rfthirteen import cases,rank,results
from v20rfthirteen_split import division
from v20rfthirteen_summary import digest

def check():
    ledger=json.loads((results/'v20rfthirteen_summary.json').read_text('utf8'))
    for name,sha in ledger['sha256'].items():
        assert digest(results/name)==sha,name
    rows=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    counts=Counter();shared={}
    for i,(key,data)in enumerate(cases()):
        if str(i)not in rows:continue
        if i in (121,137,123,157,227,159):shared[i]=(key,data)
        r=rows[str(i)]
        assert r['id']==next(iter(data.values()))[0][-1]
        assert [r['I'],r['p'],r['J']]==list(map(list,key))
        assert r['count']=={str(c):len(Y)for c,Y in data.items()}
        counts['native']+=1
        if r['method']not in ('positive triangle','leaf transfer','leaf primitive','12 transfer','chain primitive','moving chain','columns'):continue
        bank=json.loads((results/r['table']).read_text('utf8'))
        J=key[-1]
        if r['method']=='columns':
            bank={str((J,int(c))):v['b'][c] for c,v in bank.items()}
        subsets=[v[0]for v in division(J)]if len(set(J))>1 and r['method']not in ('chain primitive','columns') else [J]
        dep=rank(data)
        V={c:defaultdict(int)for c in data if c not in dep}
        assert set(bank)=={str((K,c))for c in V for K in subsets},(i,bank.keys())
        for c,z in V.items():
            for K in subsets:
                for j,w in bank[str((K,c))].items():
                    z[int(j)]+=sy.sympify(w)
                    assert -6<=int(j)<=0
        for c,weights in dep.items():
            V[c]={j:sum(sy.Rational(str(w))*V[m][j]for m,w in weights.items())for j in range(-6,1)}
        for c,z in V.items():
            ref=r['b'][str(c)]
            for j in range(-6,1):
                assert not sy.expand(z.get(j,0)-sy.sympify(ref.get(str(j),'0'))),(i,c,j)
        counts['from checkpoints']+=len(V)
        counts['independent branches']+=len(bank)
    assert counts['native']==len(rows)==ledger['tables']['native']['known_groups']
    # For these repeated denominators the isolated high-pole branch equals
    # the negative of an independent, already integrated numerator.
    for i,j,c in ((121,157,0),(137,227,0),(123,159,1)):
        if i not in shared or j not in shared:continue
        a=rows[str(i)]
        if a['method']not in ('leaf primitive','moving chain'):continue
        (I,p,J),data=shared[i]
        (_,_,K),ref=shared[j]
        assert sorted(J)==[6,*sorted(K)]
        r=(6^K[0]).bit_length()-1
        T=Counter((l,tuple(x-int(m==r)for m,x in enumerate(X)),D,w)for l,X,D,w,_ in data[c])
        assert T==Counter((l,X,D,w)for l,X,D,w,_ in ref[c])
        A=json.loads((results/a['table']).read_text('utf8'))[str((K,c))]
        B=rows[str(j)]['b'][str(c)]
        assert all(not sy.expand(sy.sympify(A.get(q,'0'))+sy.sympify(B.get(q,'0')))for q in set(A)|set(B))
        counts['shared numerators']+=1
    print(dict(counts))

if __name__=='__main__':check()
