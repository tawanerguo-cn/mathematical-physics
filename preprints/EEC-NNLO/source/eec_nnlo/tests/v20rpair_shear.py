"""Check the formal shear on uncut positive U,V axes with exact Dirichlet moments."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_cubic import *
from flint import fmpq_mpoly_ctx
from math import factorial
ctx=fmpq_mpoly_ctx.get(('x','U','V'))
x,U,V=ctx.gens()
def pol(grid,u):
    return [prod((u-w)/(v-w)for w in grid if w!=v)for v in grid]
def interpolate(fr,Y,y,idx):
    u,v=idx
    c=[Q(i,5)for i in range(1,5)]
    d=[Q(i)for i in range(3)]
    T=[ctx.constant(0),ctx.constant(0)]
    for X,F in zip(c,pol(c,x)):
        for a,A in zip(d,pol(d,U)):
            for h,B in zip(d,pol(d,V)):
                z=Y.copy();z[u]=a;z[v]=h
                L=F*A*B
                T[0]+=L*compact(fr,X,y,z)[2]
                T[1]+=L*compact(fr,X,y,shear(fr,X,y,z))[2]
    return T
def integrate(H,p,C,K):
    T=[Q(0)]*(K+1)
    for (k,a,b),q in H.terms():
        i,j,l=map(int,(k,a,b))
        if i>K:continue
        m=p-j-l-3;assert m>=0
        T[i]+=q*Q(factorial(j)*factorial(l)*factorial(m),factorial(p-1))/C**(m+1)
    return T
def run():
    D=json.loads((results/'v20rpair_cubic.json').read_text())
    cnt=0
    for E in D['sheared_supports']:
        Y={v:Q(v+1,11)for v in E}
        fr=frame(E);y=Q(5,13)
        idx=(7,11)if 7 in Y else (5,9)
        C=1+sum(q for s,q in Y.items()if s not in idx and s&1)
        P,R=interpolate(fr,Y,y,idx)
        for m in range(1,4):
            K=m
            p=(m+3)*(2 if idx[0]==7 else 1)
            a=integrate(P**m*(y+x*(1-y)),p,C,K)
            b=integrate(R**m*(1-x)*y,p,C,K)
            assert a==b,(E,m,a,b)
            cnt+=K+1
    out=dict(supports=len(D['sheared_supports']),checks=cnt)
    print(out)
    (results/'v20rpair_shear.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()
