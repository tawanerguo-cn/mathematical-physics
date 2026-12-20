"""023 with two-parent attachment to 01 and an extra 02 leaf."""
from v20jetF13_triangle import Triangle
from v20jetF13_fifth import prepare5
from v20rfthirteen import degree,jt,integral,valdict,rank,sy,results,emit
from hashlib import sha256
import json
class Shift(Triangle):
    def __init__(self,I,J):
        super().__init__(I,J[:1])
        self.J=J
    def base(self,X,d):
        v=list(super().base(X,d))
        q=degree(self.I,self.J,X)
        # E=(T*X*B+u*d)/(X*B).
        v[11]+=q;v[6]-=q;v[8]-=q
        return tuple(v)
def solve(key,data,show=False):
    I,p,J=key
    assert p==(0,1,3)and set(J)<={5,13}
    R=Shift(I,J)
    dep=rank(data);Y={}
    for c,w in data.items():
        if c in dep:continue
        W=R.expression(c,w)
        D,order,last=R.D,tuple(R.order),False
        if J==(5,):
            D,W,order=prepare5(2,R,W);order=tuple(order);last=True
        Y[c]=W
    support={a:1 for E in Y.values()for a in E}
    au=jt.audit0(D,support,order)
    checksum=sha256(repr((key,sorted(data.items()))).encode('ascii')).hexdigest()[:16]
    archive=results/f'v20rfthirteen_triple_{checksum}.json'
    done=json.loads(archive.read_text('utf8'))if archive.exists()else {}
    V={}
    for c in sorted(Y,key=lambda c:len(Y[c])):
        if str(c)not in done:
            print('triple colour',c,flush=True)
            B=integral(D,{c:Y[c]},order,last,show,triangle='fifth'if J==(5,)else True)
            done[str(c)]=valdict(B[c])
            emit(archive,done)
        V[c]={int(j):sy.sympify(z)for j,z in done[str(c)].items()}
    for c,w in dep.items():
        V[c]={i:sy.expand(sum((sy.Rational(str(z))*V[k].get(i,0)for k,z in w.items()),sy.S.Zero))for i in range(-7,1)}
    return dict(method='triple',order=order,rays=au['rays'],b={str(c):valdict(z)for c,z in sorted(V.items())})
