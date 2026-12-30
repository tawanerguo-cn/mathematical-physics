"""Exact epsilon expansion of the 434 disjoint FFf rows."""
from v20jetF import table,ortho,results,Counter,defaultdict,lru_cache,json,time
from math import comb
from v20jetF_ang import S,b,h,ctx,Q
from v20jetind_boundary import s,horizontal
from v20jetpair_exact import mul,add,zero,beta,gamma_ratio,N

@lru_cache(None)
def system(a,w,d,e):
    M=s.Matrix([[d,0],[a+w,d-a-w]])
    H=s.diag(e,e+w)
    return M,H

@lru_cache(None)
def moments(a,w,d,e,m):
    M,H=system(a,w,d,e)
    if m==0:
        return horizontal(M,H,[s.ones(2,1)]+[s.zeros(2,1)]*N,d)
    if m>0:
        T=moments(a,w,d,e,m-1)
        f,g,X,Y=m-1,m,M,M+H
    else:
        T=moments(a,w,d,e,m+1)
        f,g,X,Y=m+1,m,M+H,M
    out=[]
    for i,row in enumerate(T):
        v=f*row
        if i:v+=X*T[i-1]-Y*out[i-1]
        out.append((v/g).applyfunc(s.expand))
    return out

@lru_cache(None)
def extra(A,W,D,E):
    """b^2 B(A,W)B(D,E) 3F2(1,A,D;A+W,D+E;1)."""
    if not E[0]:return extra(D,E,A,W)
    assert A[0]>=1 and W[0]>=0 and E[0]>0
    a,w,d,e=[z[1] for z in (A,W,D,E)]
    M,H=system(a,w,d,e)
    F=moments(a,w,d,e,0)
    J=[(H.inv()*M*v)[1].expand() for v in F]
    @lru_cache(None)
    def G(i):
        if i==0:return J
        if i>0:return add(G(i-1),[z[1] for z in moments(a,w,d,e,i)],-1)
        return add(G(i+1),[z[1] for z in moments(a,w,d,e,i+1)])
    ans=zero
    for j in range(W[0]+1):
        m=A[0]-1+j
        T=zero
        for k in range(E[0]):
            T=add(T,G(D[0]-1-m+k),comb(E[0]-1,k)*(-1)**k)
        T=mul(beta((1,a),(0,w)),T)
        for r in range(m):
            t=mul(beta((1+r,a),(0,w)),[z[0] for z in moments(a,w,d,e,D[0]+r-m)])
            for k in range(1,E[0]):
                z=mul(beta((1+r,a),(0,w)),[z[0] for z in moments(a,w,d,e,D[0]+k+r-m)])
                t=add(t,z,comb(E[0]-1,k)*(-1)**k)
            T=add(T,t,-1)
        ans=add(ans,T,comb(W[0],j)*(-1)**j)
    return ans

@lru_cache(None)
def energy(J,P,A,D):
    if 7 in J:
        return mul(beta(P[0],P[1]),extra(D,A,P[3],P[2]))
    if 13 in J:
        return mul(beta(P[2],P[3]),extra(A,D,P[1],P[0]))
    return mul(beta(A,D),beta(P[0],P[1]),beta(P[2],P[3]))

def exact():
    ctx.cap=10
    tab=defaultdict(lambda:S([]))
    for n,J,X,D,k,a,d in table():
        ei=n-3-sum(D)
        m=D[4]
        f=b*b*a/d*b**k
        for j in range(-ei):f/=(-2*b-j)
        for j in range(-m):f/=(b-j)
        assert ei<=0 and m<=0
        for u,w in ortho(D,h,ei-3*b):
            P=tuple((X[i]+1+int(i<2)+u[i]-(ei if i<2 else m),4 if i<2 else 1) for i in range(4))
            A=(P[0][0]+P[1][0]+ei+u[4]-J.count(3),5)
            B=(P[2][0]+P[3][0]+m+u[5]-J.count(12),2)
            tab[n,J,P,A,B]+=w*f
    ans=defaultdict(lambda:zero)
    for (n,J,P,A,B),v in tab.items():
        if v.coeffs():
            assert v.prec>=7
            r=mul(energy(J,P,A,B),[s.Rational(str(v[i]))for i in range(N+1)])
            for key in ((n,J),(n,'all'),(0,'total')):
                ans[key]=add(ans[key],r)
    norm=mul(gamma_ratio((-2,),(1,)),[8*(-1)**i for i in range(7)])
    return {k:mul(norm,v) for k,v in ans.items()}

def run():
    st=time.monotonic()
    a=exact()
    file=json.loads((results/'v20jetF_shared.json').read_text(encoding='utf8'))
    shared={(r['n'],tuple(r['J']) if isinstance(r['J'],list) else r['J']):
            [s.sympify(v)*(-1)**((5+i)%2) for i,v in enumerate(r['exact'])]for r in file['terms']}
    total={k:add(a.get(k,zero),shared.get(k,zero))for k in set(a)|set(shared)}
    def pack(t):
        out=[]
        for (n,J),L in sorted(t.items(),key=lambda p:str(p[0])):
            V=[x*((-1)**((5+i)%2)) for i,x in enumerate(L)]
            out.append(dict(n=n,J=J,epsilon=list(map(str,V)),
                            numeric=[str(s.N(q,38))for q in V],b=list(map(str,L))))
        return out
    obj=dict(scope='K3q;4, FFf only. I=15 or 15,15 with all J, from 850 raw records.',
             powers=list(range(-5,2)),orthogonal=pack(a),overlap=pack(shared),combined=pack(total))
    (results/'v20jetF.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    print('time',time.monotonic()-st)
    for k in ((1,'all'),(2,'all'),(0,'total')):
        print(k,'[epsilon]',-total[k][-1],flush=True)
if __name__=='__main__':run()
