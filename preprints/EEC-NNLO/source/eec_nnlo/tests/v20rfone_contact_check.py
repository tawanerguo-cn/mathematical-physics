"""Independent Schwinger determinant/forest projection of the sub-subleading 7 face."""
from v20rfone_data import *
from v20rfseven import Chart,Rat
from v20jseven_path import check,paths,ring,pp,expand,exact,identity,sparse,Set,deg,mul,power
from v20jthirteen import evaluate,audit0
import sympy as sy
from itertools import combinations_with_replacement
def top2(D,E,var):
    # Expand in 1/u after squeezing, through second order including all powers b.
    x=ring().gens()[4]
    axes=tuple(i for i in var if i!=4)
    keys=Set(D).keys
    H={};tops=[];active=[]
    for i,k in enumerate(keys):
        p=pp(k);n=deg(k)[4];s=int(D[k][0,0])
        assert n<=1
        lead=p.derivative(4) if n else p
        if n:active.append((i,s,p-lead*x))
        tops.append(lead)
        expand(H,lead,identity(1),s)
    assert sum(s for i,s,r in active)==0
    for i in axes:expand(H,ring().gens()[i],sparse(1))
    K=Set(H)
    factors=[K.product([(p,1)])for p in tops]
    shifts={i:[K.product([(ring().from_dict({m:c}),1),(tops[i],-1)])for m,c in r.terms()]for i,s,r in active if r}
    out=defaultdict(Rat)
    for k,g in E.items():
        order=1+sum(k[i] for i,s,r in active)
        if order<0:continue
        assert order<=2
        w=K.one
        for i,a in enumerate(k):
            if a:w=mul(w,power(factors[i],a))
        a={i:Rat([k[i],s])for i,s,r in active if r and (k[i] or s)}
        for mask in combinations_with_replacement(a,order):
            z=g
            for i,n in Counter(mask).items():
                z*=a[i] if n==1 else a[i]*(a[i]-1)/2
            G=[w]
            for i in mask:G=[mul(v,t)for v in G for t in shifts[i]]
            for c,h in G:out[h]+=c*z
    return {k:exact(w)for k,w in H.items()},{k:v for k,v in out.items()if v},axes
def example(c,p):
    X=defaultdict(Rat)
    for i,I,J,T in source():
        if I!=(7,) or J!=(3,7):continue
        for col,j,x,d,n,q in T:
            if col!=c or tuple(k for k,v in enumerate(d)if v<0)!=p:continue
            X[I,J,tuple(x),tuple(d),0]+=Rat([0]*j+[Q(n,q)])
    R=Chart(p,(3,7),'squeeze')
    H,A,var=R.lean(R.expression(X))
    order=tuple(i for i in var if i!=1)
    a=check(H,A,order)
    assert a['bad']==[([-int(i==4)for i in order],0,-2)],a
    D,E,V=top2(H,A,var)
    last,o,cost=paths(D,V)[0]
    au=audit0(D,E,o)
    print('integrating',c,p,len(X),len(A),len(E),o,flush=True)
    ans=evaluate(D,{c:E},o,last,False)[c]
    q=json.loads((results/'v20rfone_contact.json').read_text(encoding='utf8'))
    target,=[v for j,r,col,v in q['by_group']if j==26 and c==col and tuple(r)==p]
    diff=[sy.expand(ans.get(j,0)-sy.sympify(t))for j,t in zip(range(-5,1),target)]
    assert not any(diff),diff
    return dict(group=26,color=c,edges=p,records=len(X),source=a,order=o,face=au,
                exact=True,coefficients=target)
if __name__=='__main__':
    rows=[example(c,p)for c in (4,2)for p in ((4,),(2,4))]
    (results/'v20rfone_detcheck.json').write_text(json.dumps(rows,indent=1)+'\n',encoding='utf8')
    print(rows)


