"""Unimodular transport and radial projection of the remaining Euler factors."""
from v17beta import *
from flint import fmpq_mat
U=ctx.get(('r','t','z'))
r,t,z=U.gens()
def convert(N,D,y):
    n=len(N[0][0])-1
    X=ctx.get(tuple('t'+str(i)for i in range(n))+('z',))
    Y=X.gen(y);Z=X.gen(n)
    F=[(unpack(X,f),q)for f,q in D]
    B,c=next((f,q)for f,q in F if f==1+Y)
    a=b=d=g=0
    if n>1:
        A,a=next((f,q)for f,q in F if not f.degrees()[y]and not f.degrees()[n])
        exps=[list(m[:y]+m[y+1:])for m in supp(A)if any(m)]
        assert len(exps)==n-1 and A==1+sum(X.from_dict({tuple(m[:y]+[0]+m[y:]+[0]):1}) for m in exps)
        assert abs(fmpz_mat(exps).det())==1
        T=fmpq_mat(exps).transpose().inv()
    for f,q in F:
        if f==1+Y:continue
        if f==Y*Z-Y-1:b=q;continue
        if f==Z:g=q;continue
        if n>1 and f==A:continue
        assert n>1 and f==A*B-Y*Z
        d=q
    num=U.constant(0)
    for m,v in N:
        j=m[y];w=Q(v)*(-1)**b
        assert 0<j<c+b+d
        P=r**(j-1)*(1-r)**(c+b+d-j-1)*z**(m[-1]+1-g)
        if n>1:
            alpha=list(map(int,(T*fmpq_mat([[h]for h in (m[:y]+m[y+1:-1])])).entries()))
            s=sum(alpha)
            assert min(alpha)>0 and s<a+d
            w*=Q(prod(factorial(i-1)for i in alpha),factorial(s-1))
            P*=t**(a+d-s-1)*(1-t)**(s-1)
        num+=w*P
    return (b,d),num
def groupby(data):
    A=defaultdict(lambda:U.constant(0))
    for e,ids,M in data:
        for col,u in M.items():
            (b,d),P=convert(*u)
            A[col,b,d]+=P
    return {k:v for k,v in A.items()if v}
def total(A,col):
    b=max(i for c,i,j in A if c==col)
    d=max(j for c,i,j in A if c==col)
    P=sum(u*(1-z*r)**(b-i)*(1-z*r*t)**(d-j)for (c,i,j),u in A.items()if c==col)
    return reduce_frac(P,[(1-z*r,b),(1-z*r*t,d),(z,1)])
if __name__=='__main__':
    A=groupby(json.load(gzip.open(root/'results/v17beta.json.gz')))
    print({k:len(v)for k,v in A.items()})
    for c in sorted(set(c for c,i,j in A)):
        P,F=total(A,c);print(c,len(P),F,str(P)[:260])
