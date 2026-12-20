"""N=1 direct descendants from a second three-particle propagator. Independent ledger."""
import json,sys,time,traceback
from collections import defaultdict
from v20rfamix_base import rows,denominator,path
from v20rfthirteen import solve,emit,Q,Rat,results,sy,degree,DOUBLE,EXCL
def children(tag):
    for idx,(I,J,l,P) in enumerate(rows(tag,False)):
        if I!=(13,15):continue
        T=defaultdict(lambda:defaultdict(list))
        for c,b,X,D,n,q in P:
            assert -degree(I,J,X)==l
            p=tuple(i for i,t in enumerate(D)if t<0)
            if p in EXCL:continue
            T[p][c].append((b,X,D,Q(n,q),idx))
        for p,data in sorted(T.items()):
            yield tag,(I,p,J),data
def apply_den(tag,result):
    div=1/(Rat([1])*denominator(tag,Rat([0,1])))
    assert div.prec>7
    for c,V in result['b'].items():
        Y={int(j):sy.sympify(v)for j,v in V.items()}
        F={i:sy.expand(sum(sy.Rational(str(div[i-j]))*w for j,w in Y.items()if j<=i))for i in range(min(Y,default=0),1)}
        result['b'][c]={str(i):str(w)for i,w in F.items()if w}
    return result
def ticket(tag,key):
    return tag+':'+','.join(map(str,key[1]))+':'+','.join(map(str,key[2]))
def main(tags,show=False):
    dest=results/'v20rfthirteen_children.json'
    tab=json.loads(dest.read_text('utf8'))if dest.exists()else {}
    pending=[]
    for tag in tags:
        if not path(tag).exists():continue
        for _,k,data in children(tag):
            if ticket(tag,k)not in tab and k[1]not in DOUBLE:pending.append((tag,k,data))
    pending.sort(key=lambda t:(len(t[1][1]),t[0]!='S',t[1][1]==(1,),len(t[1][2])))
    for tag,k,data in pending:
        name=ticket(tag,k)
        print(name,{c:len(w)for c,w in data.items()},flush=True)
        t=time.monotonic()
        try:
            from v20jthirteen import RatioFraction
            M=RatioFraction if tag=='S'and k[1]==(2,4)else None
            ans=apply_den(tag,solve(k,data,M,show=show))
        except Exception as exc:
            print('defer',name,repr(exc),flush=True)
            if show:traceback.print_exc()
            continue
        tab[name]=dict(tag=tag,I=k[0],p=k[1],J=k[2],count={c:len(w)for c,w in data.items()},**ans)
        emit(dest,tab)
        print('ok',name,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':main([t for t in sys.argv[1:] if not t.startswith('-')]or ['S','J','direct'],'--show'in sys.argv)
