"""Matrix angular IBP, including Gram inverse, in the last FAA ordinary boxes."""
from v20rvjet_bwmat import *
from v20rvjet_blast import last,savepart
def basis_vec(i):return tuple({(0,0,2*i+j):R(1)}for j in range(2))
def plus(*P):return tuple(aadd(*(v[i]for v in P))for i in range(2))
def scale(v,c):return tuple(asc(u,c)for u in v)
def apply(v,f):return tuple(f(u)for u in v)
def m(v):return apply(v,am)
def L0(v):return apply(v,ad0)
def L1(v):return apply(v,ad1)
def act(X,v,d=0):
    return tuple(aadd(*(asc(row,R(s.S(X[i,j]))*b+(d if i==j else 0))for j,row in enumerate(v)))for i in range(2))
def invert(X,v,d):
    a=b*R(X[0,0])+d;c=b*R(X[1,0]);f=b*R(X[1,1])+d
    x=asc(v[0],1/a)
    return x,asc(aadd(v[1],asc(x,-c)),1/f)
@lru_cache(None)
def poly(tag,n):
    if n==0:return basis_vec(0)
    a,c=slopes_m(tag)
    d=n-1;v=poly(tag,d)
    Y=act(2*(a+c),m(v),1+2*b+2*d)
    X=scale(act(c,v),-1)
    Z=scale(act(a,L0(L0(poly(tag,d-1))) if d else L0(basis_vec(1)),d),-1)
    F=L1(basis_vec(2))
    for l in range(d):F=plus(F,scale(L1(L1(poly(tag,l))),-1))
    return invert(a+c,plus(Y,X,Z,act(c,F)),1+2*b+d)
def plus_g(*P):return {u:plus(*(v[u]for v in P if u in v))for u in set().union(*P)}
@lru_cache(None)
def gram(tag,n):
    a,c=slopes_m(tag)
    k=1/(2*b-1)
    X,Y,Z=map(basis_vec,range(3))
    if n==0:return {
        (-1,0,0):scale(act(a+c,X,2*b),k),
        (-1,-1,0):scale(act(a,m(Y)),-k),
        (-1,0,-1):scale(act(c,plus(Z,scale(m(Z),-1))),-k)}
    L={e:m(v)for e,v in gram(tag,n-1).items()}
    if n==1:return plus_g(L,{(0,-1,0):scale(act(a,Y),k),(0,0,-1):scale(act(c,Z),-k)})
    return plus_g({e:scale(v,2)for e,v in L.items()},
                  {e:scale(L0(L0(v)),-1)for e,v in gram(tag,n-2).items()},
                  {(0,0,0):scale(poly(tag,n-2),-1)})
@lru_cache(None)
def wrows(tag,x,y):
    j=1 if tag=='v'else 0
    a=x+1;d=y+1-j
    assert a>=0 and d>=0
    V=plus_g(*[{e:scale(v,comb(d,i)*sign(i))for e,v in gram(tag,a+i).items()}for i in range(d+1)])
    D=[]
    for (h0,h1,h2),Y in V.items():
        for (du,dz,l),v in Y[1].items():
            D.append(((j,2-j,dz+h0,h0,0,0),(du+h0,j+h0,h1,h2,-2),4*l,sc0(v*Q(4)**h0)))
    return D
def data_gen(tag):
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,H,c in last(4,1):
        if H!=tag:continue
        assert w==z==eta==0 and g==1 and v>=0
        if tag=='v':
            yield A,nu[::-1],(f,q,p,r,y,x,v,-1),c
        else:
            for i in range(v+1):
                yield A,nu,(q,p,f,x+i,r,y,0,-1),c*sign(i)*comb(v,i)
def solve(tag):
    name='last'+tag
    j=int(tag=='v')
    if not path(name,j).exists():
        E=WBox(tag)
        D=initial(data_gen(tag),int(tag=='z'))
        T={}
        for (P,(i,x,y,r,rho,h),G),v in D.items():
            assert h==-1
            for U,V,idx,w in wrows(tag,x,y):
                k=add(P,U)+add(V,(0,r,0,0,rho)),idx+i,G
                addterm(T,k,v*w)
        Y=polyzero(E,T)
        Z=polyone(E,Y)
        R0=grouped(2,E,Z)
        E.clear()
        stash(name,j,R0)
    return compute(name,j,kernel_w(tag))
def join():
    L=[json.loads((results/f'v20rvjet_last_{tag}.json').read_text(encoding='utf8'))for tag in ('q2','q1','r','v','z')]
    V=merge(*[{int(p):s.sympify(x)for p,x in A.items()}for A in L])
    print('sum',V,flush=True)
    (results/'v20rvjet_last.json').write_text(json.dumps(V,indent=2,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':
    for tag in sys.argv[1:]or ['v','z']:savepart(tag,solve(tag))
    join()

