"""Audit of maximal-cut residues and scalar normalization, all colors."""
from v20jetdbl_over import *
from v20endFAang import groups
u=q.Symbol('u')
def cutcolors():
    V=defaultdict(Rat)
    for c,j,X,D,a,d in groups()[60][2]:
        e,p,l,f,k=D
        if min(p,k)>=0:continue
        m=X[3]-p-k-f
        if m>=0:continue
        assert m==-1
        A,B,C,_=X
        A+=l+f;B+=e;C-=e+l
        i=int(k<0)
        if i:B+=p;h=p
        else:A+=k;B+=k;C-=k;h=k
        V[c,i,A,B,C,e+f+h,l,j]+=Rat(a*(-1 if (h+l)%2 else 1),d)
    out=defaultdict(int)
    for (c,i,A,B,C,v,l,j),coef in V.items():
        if coef:out[c,i]+=q.Rational(str(coef))*x**A*y**B*r**C*u**v*(1+u)**l*b**j
    return {k:q.factor(v)for k,v in out.items()}
def reduced():
    for (c,i),z in sorted(cutcolors().items()):
        g=q.expand(q.cancel(z/(x*y*(r+x+y))))
        f=q.factor(g.coeff(u,0)-g.coeff(u,1)*(2*b-1)/(3*b-1)-g.coeff(u,-1)*(3*b-2)/(2*b-2)) if not i else 0
        yield c,i,z,f
if __name__=='__main__':
    for c,i,z,f in reduced():print(c,i,q.factor(z),f,flush=True)

