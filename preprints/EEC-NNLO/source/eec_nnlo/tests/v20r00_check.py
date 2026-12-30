"""Independent checks on the k=0 expansion and 56 one-scale families."""
from v20r00 import solve,groups,results,s,json,defaultdict
from v20r00_angle import shift,fact,average,base,Q
from v20rmv_one import selected

def direct():
    X,Y,T=Q(2,7),Q(3,11),Q(5,13)
    m=1-X-Y
    point=X,Y,m,T,1-T,X+Y,1-X,1-Y
    b=Q(2,3)
    import math
    def eval0(D):
        return sum((v.u(b)/v.v(b)if hasattr(v,'u')else v)*math.prod(q**a for a,q in zip(p,point))for p,v in D.items())
    def rat(q):return s.Rational(str(q))
    z,h=s.symbols('z h')
    x,y,t,b0=map(rat,(X,Y,T,b))
    r=1-x-y+z*x*y
    Z=z*r/(1-z+z*r)
    v=(1-Z)*t+Z*(1-t)+h
    edges={3:z*x*y,5:x*(1-z*y)*t,9:x*(1-z*y)*(1-t),6:y*(1-z*x)*v,10:y*(1-z*x)*(1-v),12:r}
    count=0
    for k,e in base.items():
        a=sum(w for j,w in edges.items()if j&k==j)
        b1=rat(math.prod(q**u for q,u in zip(point,e)))
        assert s.cancel(a.subs({z:0,h:0})-b1)==0
        for i,j in ((-1,0),(2,1)):
            for n,d in ((0,0),(0,1),(1,0),(1,1),(2,0),(0,2)):
                derivative=s.diff(a,h,d).subs(h,0)
                assert s.cancel(derivative.diff(z,n).subs(z,0)/math.factorial(n)/math.factorial(d)-rat(eval0(shift(k,n,d))))==0
                u=s.diff((a/b1)**(i+b0*j),h,d).subs(h,0)
                value=s.cancel(u.diff(z,n).subs(z,0)/math.factorial(n)/math.factorial(d))
                assert value==rat(eval0(fact(k,i,j,n,d))),(k,i,j,n,d,value)
                count+=1
    for d in range(3):
        w=(4*Z*(1-Z)*t*(1-t))**d*s.rf(s.S.Half,d)/s.rf(1+b0,d)*((1-z)*r/rat(m))**b0
        for n in range(4):
            assert s.cancel(w.diff(z,n).subs(z,0)/math.factorial(n)-rat(eval0(average(n,2*d))))==0
            count+=1
    return count

def one(limit=0):
    known=json.loads((results/'v20rmv_one.json').read_text(encoding='utf8'))
    assert 0<=limit<=known['endpoint']
    wanted={i for i,j in selected()if not j}
    covered=set()
    A=defaultdict(int)
    for (N,E),v in groups().items():
        G=set(g for g,*_ in v)&wanted
        if not G:continue
        covered.update(G)
        for c,n,h,bp,q in solve(N,E,limit,G):A[c,n,bp]+=s.sympify(q)
        if limit:print('checked chart',N,E,len(covered),flush=True)
    assert covered==wanted
    for c,m,n,bp,q in known['terms']:
        if m==1 and n<=limit:A[c,n,bp]-=s.sympify(q)
    assert all(not s.expand(v)for v in A.values())
    return dict(one_scale=sorted(covered),compared=len(A),mismatch=0)

if __name__=='__main__':
    import sys
    limit=int(sys.argv[1])if len(sys.argv)>1 else 0
    if limit:
        from v20rfguard import guard
        guard(850)
    checks=direct()
    out=one(limit)
    out['angle_checks']=checks
    if limit:out['through_n']=limit
    print(out)
    name=f'v20r00_check_{limit}.json'if limit else 'v20r00_check.json'
    (results/name).write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
