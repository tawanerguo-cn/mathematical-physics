"""Two prescriptions for the log-divergent 012 face agree after adding the contact."""
from v20endFAJ7red import read,results
from v20endFAJ7safe import subtract,Star,FractionChart,ctx
from v20jthirteen_contact import forest
from v20jseven_face import match
from v20jseven_path import check
from v20treecalc import evaltree
import sympy as s
import json
def compare(c,p):
    ctx.cap=max(ctx.cap,16)
    k=((7,15),p,(7,))
    V=read(c)[k]
    F=FractionChart if len(p)>1 else Star
    R=F(*k)
    D,E=R.lean(R.expression(c,V))
    order=R.paths(D)[0][1]
    ch=check(D,E,order)
    assert len(ch['bad'])==1
    table=evaltree(k,c,data=V,kind=F)
    assert table['forest'][0]==order
    row,adjust=match(D,E,R.vars,order,ch)
    assert row['zero']
    free=[]
    for j,(x,y,r,z),d,q,n in V:
        if r-sum(d)==-1:free.append((j,(x,y,r,z-1),(d[0],0,d[2],d[3],d[4]),q,n))
    contact=forest((61,(7,),p,(7,7)),free,c)
    Y=subtract({k:V})
    pieces=[contact]
    for h,raw in Y.items():
        kind=FractionChart if len(h[1])>1 and 4 in h[1] else Star
        pieces.append(evaltree(h,c,data=raw,kind=kind))
    delta={i:s.expand(s.sympify(table['b'].get(str(i),0))+adjust.get(i,0)
                    -sum(s.sympify(t['b'].get(str(i),0))for t in pieces)) for i in range(-7,2)}
    print('comparison',c,p,delta,flush=True)
    assert not any(delta.values())
    return dict(color=c,p=p,delta=delta,face_correction=adjust,contact=contact['b'])
if __name__=='__main__':
    G=compare(1,(4,))
    (results/'v20endFAJ7match.json').write_text(json.dumps(G,indent=1,default=str)+'\n',encoding='utf8')
