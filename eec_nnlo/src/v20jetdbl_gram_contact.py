"""Analytic continuation of a cancelled W at the unregulated A=012 face."""
import json
from v20jthirteen_contact import check,squeezed,top,paths,audit0,evaluate
from v20jetdbl_gram_tree import source,method,ctx,results,combine
from v20jetdbl_over import read as faf
def contact(c):
    out=[]
    for k,V in (faf()if c==4 else source(c)).items():
        I,p,J=k
        if I!=(7,):continue
        R=method(k)(*k)
        D,E=R.lean(R.expression(c,V))
        order=tuple(i for i in R.vars if i!=1)
        a=check(D,E,order)
        data=dict(p=p,count=len(V),source=a,b={})
        out.append(data)
        if not a['bad']:continue
        assert 4 in p
        U,T=squeezed(D,E,p,R.vars)
        ch=check(U,T,order)
        assert len(ch['bad'])==1 and ch['bad'][0][0]==[-int(j==4)for j in order]
        H,F,W=top(U,T,R.vars)
        if not F:continue
        last,o,cost=paths(H,W)[0]
        au=audit0(H,F,o)
        C=evaluate(H,{c:F},o,last,False)[c]
        data.update(order=o,terms=len(F),audit=au,b={str(i):str(v)for i,v in C.items()if v})
    return dict(rows=out,b={str(k):str(v)for k,v in combine(*(t['b']for t in out)).items()})
def run():
    ctx.cap=16
    bank={c:contact(c)for c in (0,1,2,4)}
    assert not bank[4]['b'] and not bank[0]['b']
    print([v['b'].get('-4')for v in bank.values()])
    (results/'v20jetdbl_gram_contact.json').write_text(json.dumps(bank,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

