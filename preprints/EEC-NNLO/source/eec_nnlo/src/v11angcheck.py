"""Independent fixed-shape and colliding-face checks."""
from v11angquad import *
from v11angface import face
def direct():
    # Exact evaluation of all symmetrized unprojected traces at rational orientation.
    X=(Q(3,5),Q(4,5),Q(-1,3),Q(2,7))
    # general point of the affine span; not required to be a four-dimensional event
    X=(Q(1,3),Q(2,5),Q(-1,3),Q(2,7))
    subs=lambda p:p(*X)
    w=list(map(subs,s));M={m:subs(p)for m,p in masses.items()}
    ref=defaultdict(Q)
    for k,E,p in cached():
        ref[k]+=p(*w)/prod(M[m] for m in E)
    stats={}
    for k,(D,q) in zip(cols,read()):
        z=C.from_dict({tuple(i):Q(t)for i,t in q})
        assert ref[k]==subs(z)/prod(M[m]for m in D)
        stats[k]=[len(D),len(z),int(z.total_degree()),str(ref[k])]
        log(k,stats[k])
    return stats
def walls():
    import v11angface as f
    # a=b=S, T0=3/4. Six ordered pairs, two possible collinear limits each.
    W=Q(3,4);f.S=f.a=f.b=1/(3+W);f.c=f.a*W
    x=Q(3,5);X=x*(1-x)
    A=f.a/2+f.S/3;H=1-2*A
    tree=lambda r,s,t:(2*r+s*s+t*t)/(s*t)
    q=2/X-3
    target=[tree(H,A,A)*q*q,2*tree(A,H,A)*q*2*(1-X)**2/X,0,2*tree(A,H,A)*q*(2-4*X),0,0]
    # both angular pole choices and six ordered assignments, v8 double projection includes factor 1/6
    target=np.array(list(map(float,target)))*2/float((f.a*2/3)**2)
    tab=[]
    for n in (-4,-7,7,4):
        d=Q(1 if n>0 else -1,10**abs(n));f.T=W+d;f.S=f.a=f.b=1/(3+f.T);f.c=f.a*f.T
        r=face(False)
        val=np.array([r[k][0]for k in cols])*float(abs(d))
        log(n,val,target)
        tab.append([n,val.tolist()])
    assert max(abs(np.mean([q for n,q in tab if abs(n)==7],axis=0)-target))/max(target)<1e-5
    return dict(target=target.tolist(),trials=tab)
if __name__=='__main__':
    d=walls()
    d['affine']=direct()
    (root/'results/v11angcheck.json').write_text(json.dumps(d,indent=1)+'\n')
