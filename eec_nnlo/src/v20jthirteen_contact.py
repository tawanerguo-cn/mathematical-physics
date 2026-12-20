"""Analytic-regulator contact terms of the nominally scaleless I=(7,) and (7,7) cuts."""
from collections import defaultdict
from functools import lru_cache
import json
import sys
import sympy as sy
from v20jet4 import series
from v20tree import Q,ctx,pp,Set
from v20jthirteen import Star,FractionChart,evaluate,results,audit0
from v20jseven_path import squeezed,check,paths
from v20jseven_face import top

labels=('FFF','FFA','FAA','FFf','FAf')
dest=results/'v20jthirteen_contact.json'
P=tuple(range(-5,2))


@lru_cache(None)
def data():
    G=defaultdict(lambda:defaultdict(list))
    for i,(I,J,rows)in enumerate(series()):
        if I not in ([7],[7,7]):continue
        for c,b,X,D,m,n in rows:
            p=tuple(j for j,d in enumerate(D)if d<0)
            G[i,tuple(I),p,tuple(J)][c].append((b,tuple(X),tuple(D),Q(m,n),i))
    return G


def forest(key,raw,c,show=False):
    idx,I,p,J=key
    k=Star if len(p)==1 else FractionChart
    R=k(I,p,J)
    D,E=R.lean(R.expression(c,raw))
    order=tuple(i for i in R.vars if i!=1)
    a=check(D,E,order)
    if not a['bad']:return None
    if show:print('face',idx,p,c,len(raw),a['bad'],flush=True)
    U,T=squeezed(D,E,p,R.vars)
    ch=check(U,T,order)
    assert len(ch['bad'])==1 and ch['bad'][0][0]==[-int(j==4)for j in order],ch
    H,F,V=top(U,T,R.vars)
    if not F:return None
    last,o,cost=paths(H,V)[0]
    au=audit0(H,F,o)
    B=evaluate(H,{c:F},o,last,show)[c]
    assert not any(v for k,v in B.items()if k<-5)
    return dict(id=idx,I=I,edges=p,J=J,color=c,count=len(raw),source_order=order,source_audit=a,
                squeezed=ch,face_order=o,face_terms=len(F),face_audit=au,
                b={str(i):str(v)for i,v in B.items()if v})


def save(rows,covered):
    sums={}
    for c in covered:
        vals=[sy.expand(sum(sy.sympify(v['b'].get(str(i),'0'))for v in rows if v['color']==c))for i in P]
        sums[labels[c]]=list(map(str,vals))
    out=dict(scope='Additional b=-epsilon contacts for I=7 without 15. Add once, no new input rows.',
             powers=P,values=sums,rows=rows)
    temp=dest.with_suffix('.new')
    temp.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    temp.replace(dest)
    print(sums,flush=True)


def main():
    ctx.cap=max(ctx.cap,15)
    rows=[]
    covered=[]
    for c in (4,3,0,1,2):
        for key,G in data().items():
            if c not in G or 4 not in key[2]:continue
            r=forest(key,G[c],c,'--show'in sys.argv)
            if r:rows.append(r)
        covered.append(c)
    save(rows,covered)


if __name__=='__main__':
    main()
