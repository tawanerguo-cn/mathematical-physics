"""Check nested subintegrals against other raw groups, including a 0/1 exchange."""
from v20jseven_pack import validate
from v20jseven import row,results
import sympy as sy
import json

def run():
    db,U=validate();out=[]
    for c,p,J,target,exchange in [(0,(1,2),(9,13),(1,2),False),(0,(0,1),(9,13),(0,1),False),
                                  (1,(0,1),(9,11),(2,3),True)]:
        k=((7,15),p,J);q=((7,15),target,(J[1],))
        V=U[k,c];W=U[q,c]
        assert V['method']=='nested'
        l=V['leg']
        pairs=[]
        for j,x,d,w,i in db[k][c]:
            x=tuple(y-int(n==l)for n,y in enumerate(x))
            if exchange:x,d=(x[1],x[0],*x[2:]),(*d[2:4],*d[:2],d[4])
            pairs.append((j,x,d,w,i))
        assert row(pairs)==row(db[q][c])
        a,b=V['parts'][1]['b'],W['b']
        assert all(not sy.expand(sy.sympify(a.get(t,'0'))-sy.sympify(b.get(t,'0')))for t in set(a)|set(b))
        out.append(dict(source=k,independent=q,color=c,permuted=exchange,count=len(pairs),orders=list(range(-5,2))))
    print(out)
    (results/'v20jseven_orbit.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
