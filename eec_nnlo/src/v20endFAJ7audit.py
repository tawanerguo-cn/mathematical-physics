"""Recheck potential unregulated rays using the exact numerator polynomial."""
from v20jthirteen import audit,Set
from flint import fmpq_mpoly_ctx
from math import prod

def precise(D,E,order,ray,m):
    K=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in order)+('b',))
    bp=K.gen(len(order))
    F=[]
    V=[]
    for k in Set(D).keys:
        # In this chart the Cheng-Wu gauge variable has value one.
        g=K.constant(0)
        for t,w in k:
            g+=K.from_dict({tuple(t[i]for i in order)+(0,):w})
        F.append(g)
        V.append(min(sum(a*t[i]for i,a in zip(order,ray))for t,w in k))
    M={k:v for k,v in E.items()if sum(ray)+sum(i*j for i,j in zip(k,V))<=0}
    base=tuple(map(min,zip(*M)))
    P=K.constant(0)
    for k,v in M.items():
        W=sum((coef*bp**j for j,coef in enumerate(v.coeffs())if coef),start=K.constant(0))
        P+=W*prod((g**(a-d)for a,d,g in zip(k,base,F)if a!=d),start=K.constant(1))
    if not P:return 1
    return min(sum(int(t)*r for t,r in zip(p,ray))for p in P.monoms())+sum(ray)+sum(a*u for a,u in zip(base,V))
def audit0(D,E,order):
    Z=audit(D,E,list(order),show=False)
    bad=[]
    checked=[]
    for ray,n,m in Z:
        if n or m>0:continue
        u=precise(D,E,order,ray,m)
        checked.append((ray,n,m,u))
        if u<=0:bad.append((ray,n,m,u))
    if bad:raise ArithmeticError(('unregulated',bad))
    return dict(rays=len(Z),unregulated=bad,exact=checked)
if __name__=='__main__':
    from v20endFAJ7tree import read,Star,FractionChart,ctx
    ctx.cap=max(ctx.cap,14)
    for c in range(3):
        for k,V in read(c).items():
            if k[0]!=(7,15)or 4 not in k[1]:continue
            R=(FractionChart if len(k[1])>1 else Star)(*k)
            D,E=R.lean(R.expression(c,V))
            p=R.paths(D)[0][1]
            try:z=audit0(D,E,p)
            except ArithmeticError as ex:z=ex
            print(c,k,p,z,flush=True)
