"""Compare the leaf convolution to the coefficient at u=infinity of the full W family."""
from v20jetdbl_gram_contact import *
from v20jseven_path import change,ring
from v20jetdbl_over_euler import delta
def scaled(R,D,E):
    u=1+ring().gens()[4]
    def repl(f):
        m=max(p[1]for p,v in f)
        return [(sum((ring().from_dict({p:v})*u**(m-p[1])for p,v in f),ring().constant(0)),1),(u,-m)]
    return change(D,E,repl,[(u,-1)],R.vars)
def go():
    ctx.cap=16
    ref=json.loads((results/'v20jetdbl_gram_leaf.json').read_text(encoding='utf8'))
    report={}
    for c in (4,0,1,2):
        checkrows=[];pieces=[]
        for k,V in (faf()if c==4 else source(c)).items():
            I,p,J=k
            if I not in ((),(13,)):continue
            R=method(k)(*k)
            D,E=R.lean(R.expression(c,V))
            order=tuple(i for i in R.vars if i!=1)
            a=check(D,E,order)
            if not a['bad']:continue
            assert I==(13,) and 2 in p
            G,Y=scaled(R,D,E)
            ch=check(G,Y,tuple(i for i in R.vars if i!=0))
            print('test',c,p,ch,flush=True)
            H,F,W=top(G,Y,R.vars)
            last,o,cost=paths(H,W)[0]
            au=audit0(H,F,o)
            t=evaluate(H,{c:F},o,last,False)[c]
            pieces.append(t)
            checkrows.append(dict(p=p,order=o,terms=len(F),audit=au))
        ans={str(k):str(v)for k,v in combine(*pieces).items()}
        diff=delta(ans,{}if c==4 else ref[str(c)]['b'])
        print(c,diff,flush=True)
        report[c]=dict(pieces=checkrows,difference=diff)
    assert all(not v['difference']for v in report.values())
    (results/'v20jetdbl_gram_leafcheck.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':go()

