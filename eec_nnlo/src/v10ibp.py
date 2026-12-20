"""IBP for transverse Gauss and Dirichlet kernels in the fraction simplex."""
from v9factor import read,root,json
from flint import fmpq_mpoly_ctx,fmpq_mat,fmpq as Q
C=fmpq_mpoly_ctx.get(('y','z','b'))
y,z,b=C.gens()
x=1-y-z;X=1-x;Y=1-y;Z=1-z
one=C.constant(1)
DG=x*y*z*Y*Z
DR=x*y*z*(X*Y*Z)**4
def build():
    tab={}
    for k,r in json.loads((root/'results/v9shape.json').read_text()).items():
        t=[]
        for i in (2,3):
            def embed(v):
                poly=read(v)
                return sum((c*x**int(j[5])*y**int(j[6])*(-b)**int(j[10]) for j,c in poly.terms()),one*0)
            p,d=map(embed,r['full'][i])
            if i==2:p*=3*Y*Z;d*=x
            q=p*(DG if i==2 else DR)*b*(1+b)
            assert not q%d
            t.append(q/d)
        tab[k]=t
    return tab
def ibp(W,i,G):
    # vector component along y (i=0) or z (i=1)
    u,U,V=(y,Y,Z) if i==0 else (z,Z,Y)
    if G:
        return u*U*(x*W.derivative(i)-2*b*W),b*x*(X*Y*Z)**4*W/(Y*Z)
    return (1-x-u)*((x*u*U*X)*W.derivative(i)+(b*(x-u)*U*X+3*x*u*(X-U))*W),0
def deg(p):
    return max((int(j[0]+j[1]) for j,w in p.terms()),default=-1)
def mons(n):return [(i,j-i) for j in range(n+1) for i in range(j+1)]
def sym(q):return (q+q.compose(z,y,b))/2
def s3(q):return (sym(q)+sym(q).compose(x,y,b)+sym(q).compose(z,x,b))/3
if __name__=='__main__':
    T=build()
    for k,(g,r) in T.items():print(k,deg(g),deg(r),g==sym(g),r==s3(r))
def candidates(G):
    if G:
        return {'Gmain':DG/(x*y*z),'Gy':DG/(y*z),'Gcross':DG/(Y*Z),'Gmix':DG/(y*Z),'Galt':DG/(x*Y*Z),'Gx':DG/x,'Gbase':DG}
    return {'base':DR,'cross':DR/(Y*Z),'alt':DR/(x*Y*Z),'mix':DR/(y*Z)}
def get(G,n):
    avg=sym if G else s3
    M=mons(n)
    ops=[(avg(a),s3(d) if G else 0) for a,d in [ibp(y**i*z**j,0,G) for i,j in mons(n-(2 if G else 4))]]
    basis=list(candidates(G).items())+[('m%d_%d'%(i,j),y**i*z**j) for i,j in M]
    allcols=ops+[(avg(t),0) for k,t in basis]
    return M,allcols,len(ops),[k for k,t in basis]
def pivots(G,n):
    M,cols,m,names=get(G,n)
    V=fmpq_mat([[t.subs({2:Q(7,13)})[i,j,0]for i,j in M] for t,d in cols]).transpose()
    A,r=V.rref()
    ix=[next(l for l in range(len(cols))if A[j,l]) for j in range(r)]
    print(G,n,len(M),m,r,[names[i-m] for i in ix if i>=m])
    return ix
if __name__=='__main__':
    pivots(True,6);pivots(False,15)
def solve(G,n,T):
    M,cols,m,names=get(G,n)
    ix=pivots(G,n)
    V=fmpq_mat([[cols[i][0].subs({2:Q(7,13)})[j,k,0]for j,k in M] for i in ix])
    A,r=V.rref(); rows=[M[next(l for l in range(len(M))if A[j,l])] for j in range(r)]
    import sympy as S
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import QQ
    R=QQ.poly_ring('d')
    def vec(q):
        dic={}
        for (i,j,k),w in q.terms():
            dic.setdefault((int(i),int(j)),{})[(int(k),)]=w
        return [R.ring.from_dict(dic.get(t,{})) for t in rows]
    def mat(v):return DomainMatrix.from_list([vec(q) for q in v],R).transpose()
    B=mat([cols[i][0] for i in ix]);Y=mat(list(T.values()))
    U,D=B.solve_den(Y)
    def load(q):
        return C.from_dict({(0,0,int(k)):w for (k,),w in q.items()})
    D=load(D);U=U.to_list()
    out={}
    for l,(k,q) in enumerate(T.items()):
        u=[load(row[l]) for row in U]
        assert sum((w*cols[i][0] for i,w in zip(ix,u)),0)==D*q
        h=D
        for v in u:h=h.gcd(v)
        v=D/h;u=[w/h for w in u]
        masters={names[i-m]:w for i,w in zip(ix,u) if i>=m and w}
        print(k,str(v.factor()),list(masters),flush=True)
        out[k]=(v,masters,sum((w*cols[i][1] for i,w in zip(ix,u)),0),[(i,w) for i,w in zip(ix,u) if i<m and w])
    return out
def reduce():
    T=build();g=solve(True,6,{k:a for k,(a,d) in T.items()})
    r=solve(False,15,{k:d*g[k][0]-g[k][2] for k,(a,d) in T.items()})
    return g,r
def simp(g,r):
    out={}
    for k,(d,A,_,_) in g.items():
        f,U,_,_=r[k];tab={}
        for j,p in (A|{l:v for l,v in U.items()}).items():
            q=d*b*(1+b)*(f if j in U else 1)
            h=q.gcd(p);p=p/h;q=q/h
            h=q.leading_coefficient()
            tab[j]=[str(p/h),str(q/h)]
        out[k]=tab
    return out
if __name__=='__main__':
    g,r=reduce()
    data=simp(g,r)
    (root/'results/v10ibp.json').write_text(json.dumps(data,indent=1)+'\n')
