"""Convergent Laurent blocks on a resolved cube. Exact rational core,
with Gamma, pi and log prefactors applied only at the final stage."""
from v4toric import *
from flint import fmpq_mpoly_ctx
def scalar_series(A,B,hi):
    """prod_i 1/(A_i+eps B_i), expanded to eps^hi inclusive."""
    base=F(1);t=0;rest=[]
    for a,b in zip(A,B):
        if a==0:
            assert b
            base/=b;t-=1
        else:
            base/=a
            if b:rest.append(F(-b,a))
    out=[base]+[F(0)]*(hi-t)
    for r in rest:
        for j in range(1,len(out)):out[j]+=r*out[j-1]
    return t,out
def cauchy(f,lo,hi,R=mp.mpf('0.015625'),n=64):
    x=[R*mp.expjpi(2*mp.mpf(i)/n) for i in range(n)]
    y=[f(t) for t in x]
    return {j:mp.re(mp.fsum(g*t**(-j) for t,g in zip(x,y))/n) for j in range(lo,hi+1)}
def coeffs(cube,top,K):
    """Series in the total degree truncation parameter lambda, each coefficient
    is a Laurent polynomial in eps with rational entries, times a common factor.
    K=0 gives the lambda^0 term."""
    det,A,B,fac=cube
    pole=sum(a<=0 for a in A)
    assert top+pole>=0
    M=pole+top
    d=len(A)
    C=fmpq_mpoly_ctx.get(tuple('q%d'%i for i in range(d)))
    one=C.constant(1);zero=C.constant(0)
    pref=F(det);logs=Counter()
    # f(lambda) = prod_i (1-lambda*Z_i)^(a_i+b_i eps).
    # Q f' = (R+eps T) f. Update Q,R,T incrementally.
    Q=[one];R=[];T=[]
    for p,a,b in fac:
        c=sum(p.values());pref*=F(c)**a;logs[c]+=b
        z=one-C.from_dict(p)/c
        if not z:continue
        R=[r-z*(s+a*q) for r,s,q in zip(R+[zero],[zero]+R,Q)]
        T=[r-z*(s+b*q) for r,s,q in zip(T+[zero],[zero]+T,Q)]
        Q=[r-z*s for r,s in zip(Q+[zero],[zero]+Q)]
    memo={}
    powers=[[one]+[zero]*M]
    for k in range(K+1):
        if k:
            u=[zero]*(M+1)
            for i in range(min(k,len(R))):
                g=powers[-i-1];v=R[i]-(k-1-i)*Q[i+1]
                for j in range(M+1):
                    u[j]+=v*g[j]
                    if j:u[j]+=T[i]*g[j-1]
            powers.append([p/k for p in u])
            if len(powers)>max(1,len(Q)):powers.pop(0)
        ans=defaultdict(F)
        for j,g in enumerate(powers[-1]):
            for e,v in g.terms():
                if e not in memo:
                    memo[e]=scalar_series(tuple(a+int(u) for a,u in zip(A,e)),B,top)
                t,term=memo[e]
                for i in range(min(len(term),top-j-t+1)):
                    ans[i+j+t]+=v*term[i]
        yield logs,{j:v*pref for j,v in ans.items() if v}
def summed(cubes,top,orders):
    """Apply the log-prefactor after summing the exact core."""
    ans={k:defaultdict(list) for k in orders}
    for cube in cubes:
        tot=defaultdict(F)
        for i,(logs,part) in enumerate(coeffs(cube,top,max(orders))):
            for j,v in part.items():tot[j]+=v
            if i not in ans:continue
            l=mp.fsum(q*mp.log(k) for k,q in logs.items())
            for j,x in tot.items():
                for m in range(top-j+1):
                    ans[i][m+j].append(rat(x)*l**m/factorial(m))
    return {i:{j:mp.fsum(v) for j,v in g.items()} for i,g in ans.items()}
def multiply(a,b,top):
    d=defaultdict(lambda:mp.zero)
    for j,v in a.items():
        for i,u in b.items():
            if j+i<=top:d[j+i]+=u*v
    return dict(d)
def n3(Ks,top=0):
    mp.dps=55
    # s13, s23 soft-collinear eikonal. The k=1 moment for detectors 1 & 2
    # inserts s12/2. A real term of the leading three-parton matrix element.
    order=next(sectors(1))
    d,w=tree(3,order,1,(5,6))
    cubes=[transform(R,w) for R in fan(d,w)]
    out=summed(cubes,top,Ks)
    a=cauchy(lambda e:const(3,e)/2,0,top+2)
    ref=cauchy(lambda e:mp.gamma(2-2*e)*mp.gamma(2-e)*mp.gamma(-e)**2/
        (2*mp.gamma(1-e)**2*mp.gamma(2-3*e)),-2,top)
    vals={}
    for K,q in out.items():
        v=multiply(q,a,top)
        vals[K]={j:mp.nstr(v.get(j,0),28) for j in range(-2,top+1)}
    return dict(cubes=len(cubes),orders=vals,reference={j:mp.nstr(z,28) for j,z in ref.items()})
if __name__=='__main__':
    t=time.time()
    d=n3([4,12,24,48,96,128],1)
    print(d,'seconds',time.time()-t)
    (ROOT/'results/v4series_n3.json').write_text(json.dumps(d,indent=2)+'\n')
