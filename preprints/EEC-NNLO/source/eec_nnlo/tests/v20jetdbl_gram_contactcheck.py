"""Schwinger-matrix check of every cancelled-W contact."""
from v20jthirteen_checkcontact import *
from v20jetdbl_gram_contact import source,faf

def verify():
    ctx.cap=16
    T=json.loads((results/'v20jetdbl_gram_contact.json').read_text(encoding='utf8'))
    report=[]
    for c in (0,1,2,4):
        ref={tuple(t['p']):t['b']for t in T[str(c)]['rows']}
        for (I,p,J),L in (faf()if c==4 else source(c)).items():
            if I!=(7,):continue
            D,order=graph((60,I,p,J))
            A=Set(D).input(I,p,J,order,c,q=uncut(I,p,L),scale=True)
            E={k:Rat(v.coeffs())for k,v in A.items()if v}
            bad=[t for t in audit(D,E,list(order),False)if not t[1]and t[2]<=0] if E else []
            comp={}
            if bad:
                assert len(bad)==1 and bad[0][0][order.index(4)]==-1
                H,F,V,h=raytop(D,E,tuple(sorted(order+(1,))),order,bad[0][0])
                if F:
                    last,o,cost=paths(H,V)[0]
                    audit0(H,F,o)
                    comp=evaluate(H,{c:F},o,last)[c]
            diff=[sy.expand(comp.get(i,0)-sy.sympify(ref[p].get(str(i),'0')))for i in range(-7,2)]
            assert not any(diff),(c,p,diff)
            report.append(dict(color=c,p=p,records=len(L),bad=bad,verified=True))
    print(len(report),sum(t['records']for t in report),sum(bool(t['bad'])for t in report))
    (results/'v20jetdbl_gram_contactcheck.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':verify()

