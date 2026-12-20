"""Fixed detector precision and transfer fractions for hard line 7."""
from v20jseven_path import change,pp,ring
from v20jthirteen_axes import axis

def normalize(D,Y,vars,p):
    # Reserve axis 1 as energy gauge, and scale both r,s by (x+y).
    assert 0 in vars and 1 in vars
    free=tuple(v for v in vars if v!=1)
    for i in (7,9,8):
        if i not in free:continue
        parent=1 if i==9 else 0
        def repl(f):
            m=max(q[parent]+q[i]for q,_ in f)
            if not m:return [(pp(f),1)]
            B=ring().gens()[i]
            P=ring().constant(0)
            for q,v in f:
                k=list(q);k[parent]+=k[i];k[i]=q[parent]
                P+=ring().from_dict({tuple(k):v})*(1+B)**(m-k[parent])
            return [(P,1),(1+B,-m)]
        s=ring().gens()
        jac=[(s[parent],1),(1+s[i],-2)]
        D,Y=change(D,Y,repl,jac,vars)
    x,y=ring().gens()[:2]
    H=1+x
    def repl(f):
        P=ring().constant(0)
        for q,v in f:
            k=list(q);k[1]=0
            P+=ring().from_dict({tuple(k):v})*H**(k[2]+k[3])
        return [(P,1)]if P!=1 else []
    return (*change(D,Y,repl,[(H,sum(i in free for i in (2,3)))],free),free)

