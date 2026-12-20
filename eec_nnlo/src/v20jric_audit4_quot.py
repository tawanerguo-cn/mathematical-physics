"""Integrate grouped exposed orthants using successive linear beta denominators."""
from v20jric_audit4_exp import *
from math import factorial
def beta(u,v):
    assert u>0 and v>0,(u,v)
    return Q(factorial(u-1)*factorial(v-1),factorial(u+v-1))
def omit(a,i):return a[:i]+a[i+1:]
@lru_cache(None)
def reduce0(a,L):
    g=Q(1);t=list(a)
    M=Counter()
    for P,n in L:
        h=tuple(map(min,zip(*(e for e,x in P))))
        P=tuple(sorted((tuple(i-j for i,j in zip(e,h)),x)for e,x in P))
        t=[q+n*v for q,v in zip(t,h)]
        if len(P)==1:g*=P[0][1]**n
        else:M[P]+=n
    if not a:return g
    for i,u in enumerate(t):
        active=[(P,n)for P,n in M.items()if n and any(e[i]for e,x in P)]
        if len(active)!=1:continue
        p,n=active[0]
        if max(e[i] for e,x in p)!=1:continue
        out=[]
        for poly,v in M.items():
            if not v:continue
            if poly==p:
                for j,m in enumerate((v+u,-u)):
                    out.append((tuple((omit(e,i),x)for e,x in p if e[i]==j),m))
            else:out.append((tuple((omit(e,i),x)for e,x in poly),v))
        return g*beta(u,-n-u)*reduce0(tuple(omit(t,i)),tuple(out))
    raise ValueError((a,L))
def solve(c):
    T=read(c+'_full')
    ans=defaultdict(Q);special=defaultdict(list);det=defaultdict(Q)
    for (N,j,b,k,a,L),v in T.items():
        if not v:continue
        try:
            t0=v*reduce0(tuple(i+1 for i in a),L)
            ans[N]+=t0
            det[N,2-k]+=t0
        except ValueError:
            assert N==(0,1,7,15)and c=='FAA' and j==1 and b==0
            x,y=sy.symbols('x y')
            t=sy.Rational(str(v))*x**a[0]*y**a[1]
            for p,l in L:t*=sum(x**r*y**u*sy.Rational(str(w))for (r,u),w in p)**l
            special[k].append(t)
    if special:
        assert all(not sy.cancel(sum(t)+(1/(32*y**2*(1+x)**4)if k==1 else 0))for k,t in special.items())
        # The sole remaining y integral is scale-free: int_0^1 y^-2 = -1
        # by continuation, while int_1^infty y^-2 = 1.
    print(c,dict(ans),sum(ans.values()),16*sum(ans.values()),flush=True)
    val={''.join(map(str,k)):str(v)for k,v in ans.items()}
    path0=results/f'v20jric_audit4_{c}.json'
    bydet={''.join(map(str,N)):[str(det[N,j])for j in range(3)]for N in ans}
    path0.write_text(json.dumps(dict(scope='A3_RV b^-4. Topologies absent from the table are zero except any explicitly omitted by the file name.',color=c,terms=len(T),by_N=val,detector_order=['12','02','01'],by_N_detector=bydet,A3_RV_b=str(sum(ans.values())),K_b=str(16*sum(ans.values()))),indent=1)+'\n',encoding='utf8')
    return ans
if __name__=='__main__':
    for c in sys.argv[1:]:solve(c)
