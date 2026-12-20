"""Pentagon tail left after division by F. No Gram denominator remains in this part."""
from v20rmv_eval import *
import v20rmv_cut as cut
from v20rmv_scalar import measure
from v20r01pent import push as batch
def inputs():
    T=defaultdict(lambda:defaultdict(Poly))
    for c in cut.colors:
        for l in range(2):
            H,W,K=cut.division(c,l)
            for (pw,nu,eta),v in cut.inp(W,cut.den).items():
                m,E=pw[:3],pw[3:6]
                assert not any(pw[6:])and not any(nu)and not eta
                key=(m,0,E,(0,0,0),2,nu,(0,))
                assert v.v==Poly([1])
                for det in range(3):
                    for key0,w in ([(key,v.u)]if l else measure(det,key,v.u)):
                        neg=tuple(i for i in range(3)if i!=det and key0[0][i]<0)
                        T[det,neg][c,key0]+=w
    return {k:[(c,key,w)for (c,key),w in A.items()if w]for k,A in T.items()}
def main(only=()):
    L=inputs();path=results/'v20rmv_tail.json'
    ans=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    for row in inventory():
        if row['k']or row['Z']:continue
        key=row['det'],tuple(row['neg'])
        if key not in L:continue
        data=L.pop(key)
        idx=row['id'];name=str(idx)
        if only and idx not in only:continue
        if name in ans:continue
        W,order=planned(row)
        print('start',idx,key,len(data),order,flush=True)
        T=W.make(data);M={k:v for A in T.values()for k,v in A.items()}
        rays=audit(W.conn,M,list(order),False)
        assert all(a or h>0 for u,a,h in rays)
        B,H=batch(W.conn,T,order)
        ans[name]=dict(order=order,style=W.style,rays=len(rays),profile=H,count=len(data),
            b={c:{str(k):str(v)for k,v in S.items()if v}for c,S in B.items()})
        path.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
        status('done',idx)
        cacheclear();gc.collect()
    assert not L
if __name__=='__main__':
    import sys
    main(tuple(map(int,sys.argv[1:])))
