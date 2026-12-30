"""Validation of independent root expansions and exact polynomial packing."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin import *
from v20rffin_reduce import direct
from v20rffin_hybrid import hybrid_plan,hmix,split_leaf,ratio


def poles():
    xi=(Q(0),Q(1),Q(7,3),Q(1,5),Q(9,2))
    class Data:
        one=(Q(1),())
        delta={(i,j):(b-a,()) for i,a in enumerate(xi)for j,b in enumerate(xi)if i!=j}
    T=direct(Data())
    powers=[(-4,-2,-1,-3,5),(3,-1,-2,3,-1),(5,2,-2,3,-2),(-7,4,5,2,1),
            (-1,0,0,0,1),(-2,-4,-2,-5,-3),(0,0,0,0,0)]
    for d in powers:
        for t in map(Q,range(1,20)):
            left=prod((a+t)**z for a,z in zip(xi,d))
            right=sum(v*(xi[i]+t)**m for i,m,(v,k)in T(d))
            assert left==right,(d,t,left,right)
    return len(powers)*19


def repack():
    k=((15,),(0,2),(9,))
    U,c=db(only={k})[k]
    V=solve(k,U,c)
    base=json.loads((results/'v20rffin_base_1.json').read_text(encoding='utf8'))[str(k)]
    for name,row in V['b'].items():
        checkeq(dict(b=row),dict(b=base['b'][name]))
    return dict(key=k,colors=sorted(V['b']),count=sum(c.values()))


def triangle():
    k=((15,),(0,1,2),(5,))
    U=[(c,b,x,d,v)for c in range(3)for b,x,d,v,idx in cases(c)[k]]
    V=solve(k,U,Counter(t[0]for t in U),planner=hybrid_plan)
    for c in range(3):
        T=json.loads((results/f'v20jfull_{LABEL[c]}.json').read_text(encoding='utf8'))
        ref,=[r for r in T['rows']if (tuple(r['I']),tuple(r['edges']),tuple(r['J']))==k]
        checkeq(dict(b=V['b'][str(c)]),dict(b={i:q for i,q in ref['b'].items()if int(i)<=0}))
    return dict(key=k,count=len(U),colors=sorted(V['b']))


def evaluate(D,E,point):
    """Exact coefficient polynomial and the positive base raised to b."""
    K=Set(D)
    def mon(z,d):return prod((x**a for x,a in zip(z,d)if a),start=Q(1))
    z=[sum(c*mon(point,u) for u,c in f)for f in K.keys]
    tw=mon(z,[int(D[f][0,0])for f in K.keys])
    return tw,sum((a*mon(z,u)for u,a in E.items()),start=Poly())


def ratio_cross(J):
    k=((15,),(0,1,2),J)
    U,cnt=db(only={k})[k]
    c=min(row[0]for row in U)
    G=gaussian(k,U,[c],strip=False)
    H=hmix(k,U,[c],((3,(8,)),))
    parts=split_leaf(*H,J)
    shifted=[ratio(D,E,0,1,2,k[1])for D,E in parts]
    for off in [2,5]:
        # The x_2=1 gauge is shared by the raw, transferred and ratio expressions.
        t=[Q(i+off+1,i+2) for i in range(12)]
        t[2]=Q(1)
        h=list(t)
        h[0]=t[0]/(1+t[8])
        h[8]=t[0]*t[8]/(1+t[8])
        g=list(h)
        g[3]=h[3]+h[8]
        g[8]=g[3]*h[8]/h[3]
        tw,u=evaluate(*G,g)
        v=u*(g[3]/h[3])**2
        assert (tw,v)==evaluate(*H,h)
        split=[evaluate(*A,h)for A in parts]
        assert all(a==tw for a,b in split)
        assert sum((b for a,b in split),start=Poly())==v
        jac=t[0]/(1+t[8])**2
        for (a,b),B in zip(split,shifted):
            assert evaluate(*B,t)==(tw,b*jac)
    return dict(key=k,color=c,source_count=cnt[c],points=2,parts=len(parts))


if __name__=='__main__':
    t=dict(rational_points=poles(),repacked=repack(),triangle=triangle(),
           change_of_variables=[ratio_cross(J)for J in ((10,),(10,10))])
    print(t,flush=True)
    (results/'v20rffin_reduce_check.json').write_text(json.dumps(t,indent=1)+'\n',encoding='utf8')
