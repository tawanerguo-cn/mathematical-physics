"""Two independent leading residues from the measured collinear endpoints."""
from v20raychoose import firsts
from v20treecalc import action,mzv
from v20rayform import *
import sympy as sy
from v20jetdbl_lower import dump

def f(m):return sum(z for i,z in enumerate(ring().gens()[:4])if m>>i&1)

def integrate(R,L,slope,order_index=0):
    P=set(R)|set(L)|{1,2,4,8,15}
    X={k:f(k)for k in P}
    K=getset(list(X.values()))
    paths=firsts(K,tuple(range(4)));order=paths[order_index][1]
    # Analytic regulator (s/T)^b shared across the three partial fractions.
    assert sum(R.values())==0 and sum(L.values())==0
    D={}
    for k,v in X.items():
        add(D,v,Mat([[slope*L.get(k,0)+int(k==8)-int(k==15)]]))
    ss=Set(D)
    r,a=ss.product([(v,R.get(k,0)-4*int(k==15))for k,v in X.items()])
    A={a:Mat([[r],[0],[0],[0],[0]])}
    return action(D,A,order,mzv(4),4)
def coeff(R,L,k=0):
    u,v=[integrate(R,L,i,k)for i in [0,1]]
    return tuple(map(sy.expand,[u[2],u[3],v[3]-u[3],v[4]-u[4]]))
def test(cross=False,k=0):
    A={1:1,2:2,10:-1,6:-1,14:-1}if not cross else{1:2,2:2,9:-2,6:-2}
    L={1:1,2:1,4:1,8:1,15:-4}
    p,u,dp,v=coeff(A,L,k)
    assert p==0 and dp==0
    g={1:1,6:2,4:-1,2:-1,7:-1}
    if cross:
        group=[
         (1,{1:2,2:2,9:-1,8:-1,6:-2},g),
         (-1,{1:3,2:2,9:-2,8:-1,6:-2},{9:1,6:2,4:-1,2:-1,15:-1}),
         (1,{1:3,2:1,4:1,9:-1,8:-1,6:-3},{9:1,7:1,1:-1,15:-1}),
         (-1,{1:3,2:2,9:-1,8:-1,6:-3},{9:1,7:1,1:-1,15:-1})]
    else:
        group=[
         (1,{1:1,2:2,10:-1,8:-1,6:-1},g),
         (-1,{1:1,2:2,10:-1,8:-1,14:-1},{1:1,14:2,4:-1,10:-1,15:-1}),
         (1,{1:1,2:2,10:-1,8:-1,5:-1},{2:1,15:1,7:-1,10:-1})]
    val=2*v-u
    pole=0
    for sign,R,L in group:
        _,_,s,t=coeff(R,L,k)
        pole+=sign*s;val+=2*sign*t
    assert not sy.expand(pole)
    row=[sy.expand(8*x)for x in (u,val)]
    print(cross,k,row,[x.evalf(20)for x in row],flush=True)
    return row
if __name__=='__main__':
    W={}
    for tag in [False,True]:
        u=test(tag)
        assert u==test(tag,-1)
        W['cross' if tag else 'parallel']=list(map(str,u))
    dump('residue',W)
