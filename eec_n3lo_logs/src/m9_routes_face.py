"""Projected initial-domain witnesses for section 117, at positive Green heights."""
from collections import Counter
from fractions import Fraction

from common import freeze
from witness5 import forests, matrix, verify


def solve(key):
    # Constrain the LP solver to a single thread. Check its result over Q below.
    import warnings
    from scipy.optimize import linprog, OptimizeWarning
    mat=matrix(key)
    idx=[j for j,seq in enumerate(key) for _ in seq]
    n=len(idx)
    ub=[[-int(i==j) for i in range(n)]+[1] for j in range(n)]
    ub.append([int(x==4)-int(x==0) for x in idx]+[1])
    for t in (1,2):
        ub.append([-int(x in (0,t)) for x in idx]+[1])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="Unrecognized options.*threads.*",category=OptimizeWarning)
        lp=linprog([0]*n+[-1],A_ub=ub,b_ub=[0]*(n+1)+[-1,-1],
                   A_eq=[list(v)+[0] for v in mat],b_eq=[1]*len(mat),
                   options={"threads":1},method="highs")
    assert lp.success and lp.x[-1]>0
    return [Fraction(float(x)).limit_denominator(1000000) for x in lp.x[:-1]]


def rank(A):
    a=[list(map(Fraction,row)) for row in A]
    n=0
    for k in range(len(a[0])):
        p=next((i for i in range(n,len(a)) if a[i][k]),None)
        if p is None:
            continue
        a[n],a[p]=a[p],a[n]
        t=a[n][k]
        a[n]=[x/t for x in a[n]]
        for i in range(n+1,len(a)):
            if a[i][k]:
                a[i]=[x-a[i][k]*v for x,v in zip(a[i],a[n])]
        n+=1
    return n


def support(key,code):
    # Use the full bridge for the upper envelope. Keep only strictly
    # growing Green factors for the lower envelope and the certificate.
    mode,u=key[0],int(key[1])
    n=(5 if mode=="V" else 6)+u
    r=n-2
    g=[[0]*n for _ in range(n)]
    assert len(code)==n*(n-1)//2
    for i in range(n):
        for j in range(i):
            g[i][j]=g[j][i]=int(code[i*(i-1)//2+j])
    wide=2+(mode=="A")
    a0=wide+2
    c=(0,)*wide+(1,)*(r-wide)
    assert g[0][1]<=1 and g[0][a0]==2 and g[1][a0]<=1
    assert all(g[0][i]<=1+c[i-2] and g[1][i]<=c[i-2] for i in range(2,n))
    for i in range(2,n-u):
        for j in range(2,i):
            same=((i<a0 and j<a0 and mode=="A") or (i>=a0 and j>=a0))
            assert g[i][j]<=int(same)
    S=set(range(n-u,n))
    assert all(g[i][j]<=1+(j in S) for i in S for j in range(2,n))
    seen=set(range(2,a0))
    for _ in S:
        seen.update(i for i in S-seen if any(g[i][k]==1+(k in S) for k in seen))
    assert S<=seen
    # Exactly one growing hard pair among the wide real legs.
    assert sum(g[i][j] for i in range(2,a0) for j in range(2,i))==int(mode=="A")
    e=tuple(tuple(int(i==j) for i in range(r)) for j in range(r))
    empty=(0,)*r
    marks=[tuple(sorted({e[i] for i in range(r)
                         if g[j][i+2]>0 and g[j][i+2]-c[i]==1-j}
                        |({empty} if j else set()))) for j in range(2)]
    D,W=set(),set()
    target=u+int(mode=="A")
    y=[q[2:] for q in g[2:]]
    # Each forest has at most r-1 arrows. Terms at the upper bound are
    # checked before zero-height arrows are removed.
    for f,roots,d in forests(r):
        val=0
        artificial=False
        for i,j in enumerate(f):
            if j<0:
                continue
            t=y[i][j]
            val+=t-c[j]
            if t==0:
                artificial=True
        assert val<=target
        if val<target:
            continue
        if not artificial:
            D.add(d)
        else:
            assert all(c[j]==0 for i,j in enumerate(f) if j>=0 and y[i][j]==0)
        for i,k in enumerate(roots):
            h=g[1][i+2]+g[0][k+2]-c[i]
            assert h<=2
            if h!=2:
                continue
            # In W the path to the terminal root must remain intact.
            assert g[1][i+2]>0
            if artificial:
                j=i
                while f[j]>=0:
                    assert y[j][f[j]]>0
                    j=f[j]
                assert j==k
            else:
                W.add(tuple(q+(j==i) for j,q in enumerate(d)))
    assert D and W
    return e[:wide],*marks,tuple(sorted(D)),tuple(sorted(W))


def witnesses(stat,reference=None):
    profile=Counter()
    bank=Counter()
    for line in stat.splitlines():
        if not line.startswith("face "):
            continue
        _,key,code,num=line.split()
        profile[key,code]+=int(num)
        bank[support(key,code)]+=int(num)
    assert sum(bank.values())==1626840
    rows=[]
    if reference is not None:
        assert len(reference)==len(bank)
    for i,(proj,num) in enumerate(sorted(bank.items())):
        if reference is not None:
            assert proj==freeze(reference[i]["supports"])
            w=list(map(Fraction,reference[i]["weights"]))
        else:
            w=solve(proj)
        assert w is not None,(i,proj)
        R,A,B,D,W=verify(proj,w)
        m=len(proj[0][0])
        assert rank(matrix(proj))==m+1
        clearance=m*D+A+B+(m+1)*W
        assert clearance<12
        rows.append(dict(supports=proj,weights=list(map(str,w)),count=num,
                         used=str(clearance),slack=str(min(min(w),R-W,R+A-1,R+B-1))))
    return {"heights":{k+" "+q:v for (k,q),v in profile.items()},"proof":rows}
