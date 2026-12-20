"""Dirichlet projection, independent soft power check and lower-order regressions."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin import *
from v20kq import expgen
from v20rffin_data import source,owned
from v20jetsch import partition
from itertools import product


@lru_cache(None)
def shift(n,s):
    """Gamma(n+s*b)/Gamma(1+s*b), with its b-valuation removed."""
    val=Rat([1])
    if n>=1:
        for i in range(1,n):val*=Rat([i,s])
        return 0,val
    for i in range(n,0):val*=Rat([i,s])
    return -1,1/(s*val)


def dirichlet(k,U):
    I,p,J=k
    assert not p and not set(J)-{3,7}
    n=len(I)
    out=defaultdict(Rat);colors=set()
    for c,j,x,D,v in U:
        colors.add(c)
        a=n-sum(D);d=a-3
        v0=Rat([8*v*(-1)**sum(D)])/Rat([1,1])
        ls=tuple(i for i,m in enumerate(D)for _ in range(m))
        for blocks in partition(ls):
            for labels in product((0,1),repeat=len(blocks)):
                u=labels.count(0);f=labels.count(1)
                g=v0
                for t in range(u):g*=Rat([d-t,-3])
                for t in range(f):g*=Rat([-1-d-t,2])
                P=prod((mats((),b)[z]for b,z in zip(blocks,labels)),start=ring().constant(1))
                for m,h in P.terms():
                    l=[x[i]+2+(i<2)+int(m[i])-1-d-f+(d-u if i>=2 else 0)for i in range(4)]
                    r=l[0]+l[1]+d-u-J.count(3)
                    s=r+l[2]-J.count(7)
                    ratios=[(a-2,-2,1),(l[0],4,1),(l[1],4,1),(l[0]+l[1],8,-1),
                            (r,5,1),(l[2],1,1),(r+l[2],6,-1),
                            (s,6,1),(l[3],1,1),(s+l[3],7,-1)]
                    bpow=j
                    y=g*h
                    for arg,slope,power0 in ratios:
                        e,q=shift(arg,slope)
                        bpow+=e*power0
                        y=y*q if power0==1 else y/q
                    assert bpow>=-7
                    if bpow<=0:out[c]+=y*Rat([0]*(7+bpow)+[1])
    G=expgen(lambda j:2**j+(-1)**j+2*(-4)**j+(-5)**j-(-8)**j-(-7)**j,7)
    return {str(c):{q:sy.expand(sum(sy.Rational(str(out[c][7+q-i]))*G[i]for i in range(8+q)))for q in range(-7,1)}for c in colors}


def equal(lhs,rhs):
    for c in set(lhs)|set(rhs):
        A=lhs.get(c,{});B=rhs.get(c,{})
        for i in range(-8,1):
            left=sy.sympify(A.get(i,A.get(str(i),'0')))
            right=sy.sympify(B.get(i,B.get(str(i),'0')))
            assert sy.expand(left-right)==0,(c,i,left,right)


def verify_no_edges():
    data=json.loads((results/'v20rffin_base_1.json').read_text(encoding='utf8'))
    checks=[]
    for k,V in source(1):
        I,p,J=k
        if p or set(J)-{3,7}:continue
        U=[(c,t,tuple(x),tuple(d),Q(a,v))for c,t,x,d,a,v in V]
        target=dirichlet(k,U)
        equal(data[str(k)]['b'],target)
        checks.append(dict(I=I,J=J,colors=sorted(target),count=len(U)))
    return checks


def regress():
    out=[]
    for (p,J) in [((),(3,)),((0,),(3,)),((4,),(3,)),((0,2),(5,)),((0,1),(5,)),((0,3),(5,)),((0,4),(5,))]:
        k=( (15,),p,J)
        U=[(c,b,x,d,v)for c in range(3)for b,x,d,v,_ in cases(c).get(k,[])]
        if not U:continue
        V=solve(k,U,Counter(r[0]for r in U))
        ref={}
        for c in sorted(set(r[0]for r in U)):
            tab=json.loads((results/f'v20jfull_{LABEL[c]}.json').read_text(encoding='utf8'))
            ref[str(c)],=[q['b']for q in tab['rows']if tuple(map(tuple,(q['I'],q['edges'],q['J'])))==k]
        equal(V['b'],ref)
        out.append(dict(key=k,colors=sorted(ref),count=len(U)))
    return out


if __name__=='__main__':
    d=verify_no_edges()
    print('Dirichlet',d,flush=True)
    r=regress()
    print('N=0',r,flush=True)
    (results/'v20rffin_check.json').write_text(json.dumps(dict(direct=d,leading=r),indent=1)+'\n',encoding='utf8')
