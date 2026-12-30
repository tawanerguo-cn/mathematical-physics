"""Fixed rational lookup for the hard double pole, valid for arbitrary z order."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20r10_poles import *
import sympy as sy
from itertools import product
from v20rvjet_afinal import inv,Gt
from v20rvjet_period import mat,sym
from v20rvjet_rat import eye
Z2=sy.zeta(2);Z3=sy.zeta(3);l2=sy.log(2)
basis=(sy.S.One,l2,l2**2,Z2,l2**3,Z2*l2,Z3)
def coordinates(v):
    out=[]
    for i,z in enumerate(basis):
        c=sy.expand(v)
        co=sy.S.Zero
        for t in sy.Add.make_args(c):
            rat,m=t.as_coeff_Mul()
            a,d=z.as_coeff_Mul()
            if m==d:co+=rat/a
        if co:out.append([i,str(co)])
    assert not sy.expand(v-sum(basis[i]*sy.Rational(a) for i,a in out)),v
    return out
def exact_table(mass,plain):
    E=S.Euler(mass,plain)
    V=E.V;d=V[0].rows
    # Bilinear seed and the regular Gamma factors through b^3.
    i,j=int(V[0][0,0]),int(V[1][0,0])
    v=sy.Matrix([sy.Rational(1,i)]*d+[sy.Rational(-1,j)]*d+[0]*(2*d))
    H=[sy.S.One,sy.S.Zero,-(sy.Rational(7,2)+int(plain)+i*j)*Z2,
       (3+2*int(plain)+i*j*(i+j))*Z3]
    G=[sum(H[j]*(-1)**(n-j)for j in range(n+1))/2 for n in range(cap)]
    d=len(v);T=E.T
    F0=sym(inv(mat(T[0]))[0]);F1=sym(inv(mat(T[1]))[0])
    out=[]
    for n in range(cap):
        left=v if not n else sy.zeros(d,1)
        right=sy.zeros(d,1)
        K=[sy.zeros(d,1)for i in range(3)]
        for w in product(range(3),repeat=n):
            x=v
            if n:
                g=Gt(w)
                for j in reversed(w[1:]):x=T[j]*x
                K[w[0]]+=x*g
                right+=T[w[0]]*x*g
            else:right+=x
        K[0]+=F0*left;K[1]-=F1*right
        out.append(sy.Matrix.vstack(*K))
    combined=[sum((G[n-j]*out[j]for j in range(n+1)),sy.zeros(d*3,1)).applyfunc(sy.expand)for n in range(cap)]
    ref=S.periods(E,mass,plain);pref=S.pref(plain)
    for n in range(cap):
        check=sum((pref[n-j]*ref[j]for j in range(n+1)),sy.zeros(d*3,1))
        assert (combined[n]-check).applyfunc(sy.expand).is_zero_matrix,(mass,plain,n)
    return [[coordinates(x)for x in row]for row in combined]
def run():
    local()
    T={f'{m}_{int(p)}':exact_table(m,p)for m in range(1,8)for p in (False,True)}
    counts=Counter(i for X in T.values()for row in X for w in row for i,t in w)
    print('basis',counts,flush=True)
    write(results/'v20r10_weight3.json',dict(basis=list(map(str,basis)),cap=cap,kernels=T,counts=counts))
def rational_apply(K,D):
    result=defaultdict(lambda:defaultdict(Q))
    for (p,i,(c,n)),v in D.items():
        assert not p
        for j,q in enumerate(v.coeffs()[:cap]):
            if not q:continue
            for h in range(cap-j):
                for z,t in K[h][i]:
                    result[colors[c],n,j+h-5][z]+=q*Q(t)
    return result
def final(T):
    return {k:sy.expand(sum(basis[j]*sy.Rational(str(v))for j,v in val.items())) for k,val in T.items()if any(val.values())}
def run_old():
    local();K=read(results/'v20r10_weight3.json')['kernels']
    T=defaultdict(lambda:defaultdict(Q))
    for name,Z in K.items():
        D={((),i,(c,n)):Series([Q(x)for x in w[:cap]],prec=cap)for c,n,i,w in read(results/'v20r10_ibp'/(name+'.json'))['moments']}
        for k,X in rational_apply(Z,D).items():
            for s,v in X.items():T[k][s]+=v
    ref={(c,n,j):sy.sympify(q)for c,n,_,j,q in read(results/'v20r10_sum.json')['terms']if j<=-2}
    assert final(T)==ref
    print('matches',len(ref),flush=True)
if __name__=='__main__':run();run_old()
