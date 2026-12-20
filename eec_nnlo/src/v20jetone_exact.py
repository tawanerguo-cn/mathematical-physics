"""Exact K3q;4 coefficients in an alternating Euler-sum basis through b=1 power."""
import json
from itertools import product
from collections import Counter,defaultdict
from functools import lru_cache
from time import perf_counter
import sympy as s
from mpmath import mp
from v20jetone import systems,groups,results
from v20kq import expgen
from flint import fmpq_mat as Mat,fmpq as Q

def periods(N):
    from moments_euler import generate,shuffle
    table={():s.S.One,(0,):s.S.Zero,(1,):s.S.Zero,(-1,):s.log(2)}
    for n in range(2,N+1):generate(n,table)
    @lru_cache(None)
    def G(w):
        if w in table:return table[w]
        if w[0]==1:D=shuffle((1,),w[1:])
        elif w[-1]==0:D=shuffle(w[:-1],(0,))
        else:raise KeyError(w)
        return s.expand(-sum((t*G(v) for v,t in D.items() if v!=w),s.S.Zero)/D[w])
    return G

def word_numeric(w,N=250):
    # No endpoint singularities when w[0]!=1 and w[-1]!=0.
    @lru_cache(None)
    def middle(w):
        if not w:return [mp.one]+[mp.zero]*N
        c=middle(w[1:])
        d=[mp.zero]
        a=w[0]
        if a==0:
            assert not c[0]
            return [mp.zero]+[c[n]/n for n in range(1,N+1)]
        val=mp.zero
        for n in range(1,N+1):
            val=(val-c[n-1]/2)/a if n==1 else (val/2-c[n-1]/2)/a
            d.append(val/n)
        return d
    return mp.fsum((-1)**n*mp.fsum(middle(tuple(1-j for j in w[:n][::-1])))*mp.fsum(middle(w[n:])) for n in range(len(w)+1))

def mult(a,b):
    return [s.expand(sum(a[j]*b[i-j]for j in range(i+1))) for i in range(min(len(a),len(b)))]

def bottom(G,N,t):
    # b times the lambda integral, with extra (1-lambda)^(t b).
    def beta(a,b):
        k=expgen(lambda j:(-a)**j+(-b)**j-(-a-b)**j,N)
        return [s.Rational(1,a)*x for x in k]
    U=beta(2,2+t);V=beta(1,3+t)
    T=(s.Matrix([[1,0],[1,0]]),s.Matrix([[3+t,0],[-1,2+t]]))
    out=[]
    for k in range(N+1):
        g=s.S.One if k==0 else s.S.Zero
        if k:
            for w in product((0,1),repeat=k-1):
                v=s.Matrix([1,1])
                for j in reversed(w):v=T[j]*v
                g+=v[1]*G((0,)+w)
        R=s.Matrix([U[k],V[k],s.expand(g)])
        S=s.Matrix([-s.Rational(2,2+t)*U[k],-V[k]/(3+t),-s.Rational(4+t,(3+t)*(2+t))*V[k]])
        out.append([R,S,s.zeros(3,1),s.zeros(3,1)])
    return out

def start(arg,A,G,N,base,more):
    # F(y)=sum_{rho} (1-y)^(rho*b) C_rho + higher powers.
    T=base if arg!=3 else more
    branch=arg in (1,3)
    M=expgen(lambda j:(-8)**j+2**j-(-6)**j,N)
    mats=[]
    for k in range(N+1):
        W=[]
        for j in range(4):
            v=base[k][j]
            W.append(v if arg<0 else v.col_join((4 if branch else 1)*v))
        x=s.Matrix.vstack(*W)
        assert A[1]*x==4*x
        y=s.zeros(A[1].rows,1)
        if branch:
            for j in range(4):
                for i in range(k+1):y[6*j+3:6*j+6,0]+=-3*M[i]*T[k-i][j]
            y=y.applyfunc(s.expand)
            assert (A[1]*y-6*y).applyfunc(s.expand)==s.zeros(A[1].rows,1)
        mats.append((x,y))
    return mats

def kernel(A,G,N):
    a=[Mat([[int(x)for x in row]for row in q.tolist()])for q in A]
    d=A[0].rows
    bank={():Mat([[int(i==j)for j in range(d)]for i in range(d)])}
    for n in range(N):
        if n:
            for w in product((0,1,2),repeat=n):bank[w]=a[w[0]]*bank[w[1:]]
        for i in (1,2):
            acc=defaultdict(lambda:Mat(d,d))
            for w in product((0,1,2),repeat=n):
                u=bank[w]
                if not u:continue
                f=G(tuple((0,1,-1)[x]for x in w[::-1]+(i,)))
                if not f:continue
                for term in s.Add.make_args(f):
                    r,p=term.as_coeff_Mul()
                    acc[p]+=u*Q(str((-1)**n*r))
            yield n+1,i,sum((s.Matrix([[s.Rational(str(x))for x in row]for row in u.tolist()])*p for p,u in acc.items()),s.zeros(d))

def transport(arg,G,N,base,more):
    A=systems(arg)[1]
    d=A[0].rows
    C=start(arg,A,G,N,base,more)
    R=[[s.zeros(d,1)for n in range(N+1)]for j in range(3)]
    R[1]=[-x/4-y/6 for x,y in C]
    for n,i,K in kernel(A,G,N):
        for k in range(N-n+1):R[i][n+k]+=K*(C[k][0]+C[k][1])
    inv=-A[0].inv()
    for k in range(N+1):
        for i in (1,2):R[i][k]=R[i][k].applyfunc(s.expand)
        R[0][k]=(inv*(A[1]*R[1][k]+A[2]*R[2][k])).applyfunc(s.expand)
    return R

def solve():
    data=json.loads((results/'v20jetone_rows.json').read_text(encoding='utf8'))
    N=data['cap']-1
    tic=perf_counter()
    G=periods(N);base=bottom(G,N,0);more=bottom(G,N,2)
    weights=defaultdict(list)
    for i,c,arg,j,k,poly in data['rows']:
        q=list(map(s.Rational,poly))
        weights[arg].append((i,c,j,k,q+[s.S.Zero]*(N+1-len(q))))
    ans=defaultdict(lambda:[s.S.Zero]*(N+1))
    for arg,terms in weights.items():
        R=transport(arg,G,N,base,more)
        for i,c,j,k,poly in terms:
            x=ans[i,c,k%3==0]
            for p,t in enumerate(poly):
                if t:
                    for n in range(N+1-p):x[p+n]+=t*R[j][n][k]
        print('arg',arg,round(perf_counter()-tic,2),flush=True)
    pref=expgen(lambda j:2**j+2*(-2)**j+(-6)**j-(-3)**j-(-8)**j,N)
    norm=mult(pref,[2*(-1)**j*(j+1)for j in range(N+1)])
    bub=mult(norm,[2*t for t in expgen(lambda j:2*(-1)**j-(-2)**j,N)])
    by_group={};total={c:[s.S.Zero]*(N+1)for c in range(5)}
    audit={}
    for i,I,J,P,T in groups():
        entry={}
        audit[i]=dict(I=I,J=J,records=len(P),nonscaleless=len(T))
        for c in sorted({v[0]for v in T}):
            row=mult(norm,ans[i,c,False]);extra=mult(bub,ans[i,c,True])
            v=[s.expand(x+y)for x,y in zip(row,extra)]
            entry[c]=v
            for k,t in enumerate(v):total[c][k]+=t
        by_group[i]=entry
    total={c:list(map(s.expand,V))for c,V in total.items()}
    mp.dps=65
    symbols=set().union(*(x.free_symbols for T in by_group.values()for V in T.values()for x in V))
    numbers={}
    for g in symbols:
        assert str(g).startswith('G')
        w=tuple(-1 if x=='M'else int(x) for x in str(g)[1:])
        t=word_numeric(w,260)
        assert abs(t-word_numeric(w,220))<mp.mpf('1e-57')
        numbers[g]=s.Float(str(t),62)
    def decimal(row):
        return {c:[str(s.N(x.subs(numbers),32))for x in V]for c,V in row.items()}
    bnum=decimal(total)
    out=dict(scope='K3q;4 one triple invariant, I=7,7^2,13,13^2; 8 exp(-3 gamma b)/(h Gamma(h)^3) included.',
             colors=['FFF','FFA','FAA','FFf','FAf'],powers=list(range(-5,N-4)),audit=audit,b=total,b_numbers=bnum,
             epsilon={c:[(-1 if k%2==0 else 1)*x for k,x in enumerate(V)]for c,V in total.items()},
             by_group_b=by_group,by_group_numeric={i:decimal(row)for i,row in by_group.items()},
             euler_constants={str(k):str(v)for k,v in numbers.items()})
    (results/'v20jetone_answer.json').write_text(json.dumps(out,indent=1,default=str)+'\n',encoding='utf-8')
    print('total',bnum,'runtime',perf_counter()-tic)
    print('Euler constants',numbers)
if __name__=='__main__':solve()
