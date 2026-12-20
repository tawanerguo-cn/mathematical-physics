"""Check all delivered topologies and compare changed charts with raw forest projections."""
from v20jetF13_jr_chart import *
from collections import Counter

def test():
    cnt=Counter()
    for col in range(3):
        t=json.loads(path(0,col).read_text(encoding='utf8'))['rows']
        assert len({rowkey(q)for q in t})==len(t)
        assert {rowkey(q)for q in t}=={k for k in jobs0.values()if k in cases(col)}
        for q in t:
            assert q['count']==len(cases(col)[rowkey(q)])
            assert all(not w['unregulated']for w in q['audit'])
            cnt[col]+=q['count']
    assert cnt=={0:276,1:458,2:263}
    out=[]
    for i,J in [(64,()),(86,()),(94,()),(24,(6,))]:
        key=(*jobs0[i][:2],J)
        A=load(0)[key]
        T=cases(0)[key]
        _,D,X,order=next(mk(i,0,T,key=key))
        cand=paths0(frozenset(k for k in D if len(k)>1),order)
        if cand:order=cand[0][0]
        print(i,order,len(X),flush=True)
        W=calc(D,{0:X},order,False,not cand)[0]
        for j in range(-7,2):
            z=sy.expand(W.get(j,0)-sy.sympify(A['b'].get(str(j),'0')))
            assert z==0,(i,j,z)
        out.append(dict(chart=i,key=key,weight=sum(t!=0 for t in W.values()),rows=len(T),order=order,exact=True))
    (results/'v20jetF13_jr_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(dict(cnt),'four chart comparisons passed')
if __name__=='__main__':test()
