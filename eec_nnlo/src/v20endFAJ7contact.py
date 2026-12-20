"""Analytic-regulator completion of the W-cancelled term in the J7 descent."""
from v20endFAJ7red import read,results
from v20jthirteen_contact import forest,ctx
from v20jetdbl_over_sum import combine
import json

def source(c):
    for (I,p,J),V in read(c).items():
        if I!=(7,15)or 4 not in p:continue
        out=[]
        for j,(x,y,r,s),d,q,n in V:
            if r-sum(d)!=-1:continue
            assert d[1]==1
            out.append((j,(x,y,r,s-1),(d[0],0,d[2],d[3],d[4]),q,n))
        if out:yield (61,(7,),p,(7,7)),out
def run():
    ctx.cap=max(ctx.cap,16)
    bank={}
    for c in range(3):
        rows=[]
        for key,V in source(c):
            v=forest(key,V,c)
            if v:rows.append(v)
            print(c,key,len(V),v['b'].get('-4')if v else None,flush=True)
        total=combine(*(v['b']for v in rows))
        bank[c]=dict(rows=rows,b=total)
    (results/'v20endFAJ7contact.json').write_text(json.dumps(bank,indent=1,default=str)+'\n',encoding='utf8')
    return bank
if __name__=='__main__':run()
