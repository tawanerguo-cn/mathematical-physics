"""Frobenius starts and one Euler integration for the coupled five-line systems."""
from v20backneg5_box import *
from v20backgap01_logsolve import gg
from v20backgap01_energy import regular
def seeds(e,cap):
    q=(e-1)*S
    a=-1+q;c=1+q
    # Gamma(1-b) from the box; norm is stripped until the last contraction.
    z=gg((a,c),(a+c,))
    A=reg(combine(z,gg((1+S,1+S),(2+2*S,))))
    B=reg(combine(z,gg((1,-1,S,S),(2*S,))))
    l=1/(1+S)
    u=1/(2+S)
    def blocks(t,s0,order):
        M=s.zeros(96,1)
        for k,j in enumerate((1/a,-1/c)):
            p=s.series(j*t,S,0,order+1).removeO().expand()
            r=s.series(j*s0,S,0,order+1).removeO().expand()
            for m in range(4):
                i=m*24+k
                coeff=p.coeff(S,order-m)
                hi=r.coeff(S,order-m)
                M[i]=coeff
                M[i+3]=hi
                M[i+6]=-coeff
                M[i+9]=-hi
        return M
    Y=[];W=[]
    for n in range(cap+1):
        so=A[n]*l
        ha=-B[n]/S
        Y.append(blocks(so,so+ha,2))
        W.append(blocks(so*u,so*u+ha/S,0))
    return Y,W
def reduce_int(e,cap):
    st=monotonic()
    J=connection(e)[-1]
    # tau^2 .. tau^-1 initially, then tau^0 .. tau^-3 after the final endpoint inverses.
    M=list(map(lift,J));D=list(map(mat,M))
    Y,W=seeds(e,cap)
    seeds0=[split(v)for v in Y]
    sh=kron(s.Matrix(4,4,lambda i,j:int(i+2==j)),s.eye(24))
    R=invlift(J[1],2)[:96,:96]
    print('boundary',e,cap,round(monotonic()-st,2),usage(),flush=True)
    out=[]
    for n in range(cap+1):
        assert (M[0]*W[n]-sh*Y[n]).applyfunc(s.expand).is_zero_matrix
        H=regular(D,seeds0,n)
        end=sum((U*x for U,x in zip(M,H)),Y[n]).applyfunc(s.expand)
        H=[sh*x for x in H]
        H[0]+=W[n]
        H[1]-=R*end
        assert sum((U*x for U,x in zip(M,H)),s.zeros(96,1)).applyfunc(s.expand).is_zero_matrix
        out.append(vert(H).applyfunc(s.expand))
        print('weight',n,round(monotonic()-st,2),usage(),flush=True)
    return out

def contract(e):
    table=load(e,'last')
    first=min(v.valuation()for v in table.values()if v.length())
    cap=7-first
    print('orders',e,first,cap,flush=True)
    assert cap<=6
    U=reduce_int(e,cap)
    N=norm_series(gg((-1,),()))
    C=defaultdict(lambda:s.S.Zero)
    for (p,k,col),q in table.items():
        assert not p
        for degree in (0,1):
            # Shift by one lifted coefficient to retain the S^-1 pole.
            if (k%96)//24+degree>=4:continue
            idx=k+24*degree
            for n,g in enumerate(q.coeffs()):
                if not g:continue
                val=s.Rational(str(g))
                for m in range(8-n):
                    if U[m][idx]:
                        for j in range(8-n-m):
                            C[col,n+m+j-8,degree]+=val*U[m][idx]*N[j]
    return {k:s.expand(v)for k,v in C.items()if s.expand(v)}
def join():
    T={}
    for e in (5,-5):
        R0=contract(e)
        save(2,{},dict((('B',*k),v)for k,v in R0.items()),f'B{e}')
        T[e]=R0
    C={};rows0=json.loads((results/'v20backneg5_2simple.json').read_text('utf8'))
    for key in set(T[5])|set(T[-5]):
        c,j,d=key
        value=s.expand((T[5].get(key,0)+(-1)**d*T[-5].get(key,0))*s.Rational(5**d,2))
        if value:
            assert j>=-5,(key,value)
            C['B',c,j,d]=value
    print('central',C,flush=True)
    counts={tuple(k):u for k,u in rows0['count']}
    for t,d,c,v,l,h,p in rows(2,'B'):counts[t,d]=counts.get((t,d),0)+1
    for tag,c,j,d,v in rows0['parts']:C[tag,c,j,d]=s.sympify(v)
    save(2,counts,C,'')
if __name__=='__main__':
    install(850)
    join()
