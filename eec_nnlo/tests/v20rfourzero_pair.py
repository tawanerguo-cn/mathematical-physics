"""The first two rays also admit a Beta integral and one elementary integral."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero import *
from v20rvjet_rat import gamma,b
from v20r00_chart import pp
from v20rayform import fkey,ring
from math import prod,comb
from functools import lru_cache
def values(X,v):
    def mono(e):return prod((q**int(n)for q,n in zip(v,e)if n),start=Q(1))
    return [sum(mono(p)*c for p,c in k)for k in X.keys]
def evaluate(A,vals,shape):
    y=Mat(*shape);p=prod
    for key,M in A.items():
        x=p((c**int(i) for c,i in zip(vals,key)if i),start=Q(1))
        y+=M*x
    return y
def beta_pair(A,X,v):
    f,w,p,a,d,_,_=v
    H=1+a+d;T=(w/(1+w))*p/(1+p)*(1+a/(1+f))
    B=p/(1+p)*(1+a/(1+f))+H/(1+p)
    dif=B-T
    # Recognize c,e,H and the quadratic F numerator by their supports.
    i,j=X.lookup[fkey(ring().gens()[5])],X.lookup[fkey(ring().gens()[6])]
    k,l=sorted([r for r,q in enumerate(X.keys)if r not in(i,j)and any(e[5]or e[6]for e,c in q)],key=lambda r:len(X.keys[r]))
    V=values(X,v)
    assert V[k]==H+v[5]+v[6] and V[l]==(v[5]*T+v[6]*B)*(1+w)*(1+f)*(1+p)
    V[k]=V[i]=V[j]=Q(1);V[l]=(1+w)*(1+f)*(1+p)
    @lru_cache(None)
    def pair(h,r,eta,u):
        m=2+h+r
        assert min(h,r)>=0
        q,g=gamma(((m-u,1),(u-eta-m,1)),((-eta,2),))
        J=q*b**2*(H**(m-u+eta)/dif**(h+r+1))
        B0=Series([0],prec=9);T0=Series([0],prec=9)
        for a0 in range(h+1):
            for d0 in range(r+1):
                c=comb(h,a0)*comb(r,d0)*(-1)**a0*B**(h-a0)*(-T)**(r-d0)
                e=1+a0+d0-u
                S=J/(b+e);assert S.val()>=0
                coef=S.series(8)
                R=Series([Q(str(coef.get(t,0)))for t in range(9)],prec=9)*c
                B0+=R*(B**e);T0-=R*(T**e)
        return B0,T0
    D=defaultdict(lambda:Mat(9,1))
    for key,M in A.items():
        c=prod((x**int(j0)for x,j0 in zip(V,key)if j0),start=Q(1))
        D[key[i],key[j],key[k],-key[l]]+=M*c
    b0=Series([0],prec=9);t0=Series([0],prec=9)
    for key,M in D.items():
        if not M:continue
        x=Series(M.entries(),prec=9);b1,t1=pair(*key)
        b0+=x*b1;t0+=x*t1
    return b0,t0
def recompute(N,E,plan,col,n,points,mode):
    _,_,piv,order=plan
    assert piv==0 and tuple(order[:2])==(6,5)
    W=Pack(N,E,piv,8);D=W.D
    X=Set(D);Z=mzv(8);C=Z.base
    A=restore(root/f'pack_{col}_{n}.gz')
    if not A:return dict(color=colors[col],n=n,method='vanishing packed numerator',exact=True)
    direct=[beta_pair(A,X,v)for v in points]
    from v20rfourzero_beta import charts
    X2,G,reduce=charts()
    assert X2.keys==X.keys
    ys=reduce(A)
    for v,pair in zip(points,direct):
        for k in range(2):
            y=evaluate(ys[k],values(Set(G[k]),v),(9,1))
            assert all(y[q,0]==pair[k][q]for q in range(9)),(col,n,k,y,pair[k])
    del ys
    base=tag(col,n,mode)
    if (col,n)!=(0,-1) or not base.with_name(base.name+'_s1.gz').exists():
        return dict(color=colors[col],n=n,method='independent double binomial',exact=True)
    level=8
    for i in range(2):
        skip=min((q for q in range(level)if any(M[q,k]for M in A.values()for k in range(M.ncols()))),default=level)
        if skip:
            level-=skip;Z=mzv(level);C=columns(C,range(Z.r))
        L=Stage(D,order[i:])
        q=Set(D).lookup.get(L.x0);drop=q is None or all(u[q]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        base=tag(col,n,mode)
        A=restore(base.with_name(base.name+f'_s{i}.gz'))
    d=C.nrows()
    if d==4:lT=Mat([[2,-1,0,0]])
    elif d==5:lT=Mat([[1,Q(-1,2),0,0,0]])
    else:raise ArithmeticError(('expected two-scale rank',d))
    lB=lT+Mat([[0]*(d-2)+[-1,1]])
    g=expgen(lambda j:(-1)**j*(2-2**j),level)
    assert all(s.expand(Z.expressions(l*C)[0]-sum(g))==0 for l in (lT,lB))
    for f,M in D.items():
        for l in (lT,lB):
            y=l*M
            assert y==l*(y[0,0]/l[0,0]),(pp(f),l,y)
    for v,(B,T)in zip(points,direct):
        R=evaluate(A,values(Set(D),v),(level+1,d))
        for q in range(level+1):
            y=Mat([R.tolist()[q]])
            assert y==lB*B[q+8-level]+lT*T[q+8-level],(col,n,q,y,B,T)
        for q in range(8-level):assert B[q]==T[q]==0
    return dict(color=colors[col],n=n,method='double binomial and two transports',rank=d,exact=True,level=level)
def main():
    N,E,ids,plan=params()
    pts=[tuple(Q(num+i,num+1+2*i)for i in range(7))for num in (2,4)]
    rows=[]
    for path in sorted(root.glob('pack_*.json')):
        for col,n in load(path):
            row=recompute(N,E,plan,col,n,pts,'front');print(row,flush=True)
            rows.append(row)
    assert rows
    save(results/'v20rfourzero_pair.json',dict(group=62,points=[[str(a)for a in w]for w in pts],
        method='Beta radial and elementary barycentric projection of alpha3/alpha4',cases=rows,
        result_sha256=sha256(outpath.read_bytes()).hexdigest()))
if __name__=='__main__':main()
