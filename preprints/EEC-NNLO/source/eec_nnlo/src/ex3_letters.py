"""Generic p,z poles from the surviving rational coefficients and dlogs."""
from ex3_stack import *
from collections import Counter
P,Z=vars[:2]
@lru_cache(None)
def monomial(i,j,k):return P**i*(1-P)**j*(1-P*Z)**k
def substitution(f):
    def form(f):
        m=int(f.degrees()[1])
        return sum((n*monomial(int(i),int(j),m-int(j)) for (i,j,k,l),n in f.terms()),zero),m
    a,n=form(f.n);b,m=form(f.d)
    return F(a*(1-P*Z)**max(m-n,0),b*(1-P*Z)**max(n-m,0))
def name(h):return str(h).replace('q','z')
def syspoles(V,M,W,N,tabs):
    conn=Counter()
    den=Counter()
    for h in {h for row in N for j,h,n in row}:
        f=substitution(h)
        for t in [f.n,f.d]:
            for a,n in t.factor()[1]:
                if a.degrees()[0]:conn[F(a)]=1
    maxdiff=-1000
    for f in chain(*[t.values() for t in tabs]):
        s=substitution(f)
        maxdiff=max(maxdiff,int(s.n.degrees()[0]-s.d.degrees()[0]))
        for a,n in s.d.factor()[1]:
            if a.degrees()[0]:den[F(a)]=max(den[F(a)],int(n))
    D=conn|Counter({a:1 for a in den})
    H=D|den
    B=H-D
    def degree(t):return sum(int(a.n.degrees()[0])*int(n) for a,n in t.items())
    def show(t):return {name(a):int(n) for a,n in sorted(t.items(),key=lambda x:name(x[0]))}
    assert max(int(a.n.degrees()[0]) for a in D)<=2
    wV=[{0:0,2:1,3:2}[len(k)] for k in V]
    wW=[wV[i]+(t=='I') for t,i,b in W]
    for weights,mat in [(wV,M),(wW,N)]:
        for i,row in enumerate(mat):
            assert all(weights[i]==weights[j]+1 and i>j for j,f,n in row)
    return dict(angular={'rows':len(V),'edges':sum(map(len,M)),'weights':dict(Counter(wV))},
                outer={'rows':len(W),'edges':sum(map(len,N)),'weights':dict(Counter(wW))},
                dlog=show(conn),rational_den=show(den),D=show(D),B=show(B),
                deg_D=degree(D),deg_B=degree(B),deg_H=degree(H),max_num_minus_den=maxdiff,
                hermite_dim=degree(H)+max(0,1+maxdiff))
if __name__=='__main__':
    d=syspoles(*read_stack())
    print(json.dumps(d,indent=2))
    (ROOT/'results/ex3_letters.json').write_text(json.dumps(d,indent=2)+'\n')
