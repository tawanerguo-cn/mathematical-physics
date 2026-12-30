"""Connected and disconnected ordinary boxes for the first three colors."""
from v20rvjet_bsys import *
COLORS=('FFF','FFA','FAA')
BOX=(0,1,3,7)
def classify(E):
    return 'iso' if max(E)<8 else 'q' if 13 in E else 'p'
@lru_cache(None)
def original_boxes():
    T=defaultdict(lambda:defaultdict(Poly))
    families=defaultdict(list)
    for c,E,M,P in rows():
        if c not in COLORS or M!=BOX:continue
        tag=classify(E)
        families[c,tag].append([c,list(E),list(M)])
        for (core,k,X,Z,A,nu,eta),d,w in lower(E,M,P):
            assert not eta
            if 14 in E or (E[0]==6 and 13 not in E):
                core=core[::-1];X=X[::-1];Z=Z[::-1];nu=nu[::-1]
            elif tag=='q':
                core=core[1],core[0],core[2]
                X=X[0],X[2],X[1]
                Z=Z[0],Z[2],Z[1]
            assert not Z[0]+Z[1]
            T[c,tag][A,nu,core+X+(-Z[2],0)]+=Poly([0]*d+[w])
    assert sum(map(len,families.values()))==67
    return T,families
def ordinary(c,tag):
    T=original_boxes()[0][c,tag]
    for (A,nu,p),v in T.items():
        if v:yield A,nu,p,scalar(v)
def sc0(x):
    assert x.val()>=0
    if not x:return ss(0)
    return Series(x.u.coeffs(),prec=NQ)/Series(x.v.coeffs(),prec=NQ)
@lru_cache(None)
def afac(A,nu,flip):
    n,Gn=norm()
    g,G,T=atoms(A,nu)
    return combine(Gn,G),[(adj(p,flip),i,g*n*v) for p,i,v in T]
def initial(spec,flip):
    Y={}
    for A,nu,(p,q,f,x,y,r,z,h),op in spec:
        G,A0=afac(A,nu,flip)
        s0=sign(h)
        X=(1+q+f+r+2*h,1+p+x+y+z+2*h,f,q,0,0)
        rho=-2-x-y-r-z-2*h
        for P,i,W in A0:
            k=(i,x,y,r,rho,h)
            addterm(Y,(add(X,P),k,G),cv(op*W)*s0)
    return compress(Y,1)
@lru_cache(None)
def general(j,x,y,h):
    if h:
        if x==-1:
            # Only the measured 12 contraction can have this pole.
            # m(1-m)-d^2=m(1-u-z)^2+(1-m)(u-z)^2 keeps the
            # u-z and 1-u-z singularities in disjoint terms.
            assert h==-1 and y>=0 and j==2
            X=ang(j,0);Y={(0,0,1):R(1)};Z={(0,0,2):R(1)}
            c=3*b
            D={(-1,-2,0):asc(am(X),(2*b+c)/(2*b-1)),
               (-1,-2,1):asc(am(Z),-c/(2*b-1)),
               (-1,0,-1):asc(aadd(Z,asc(am(Z),-1)),-c/(2*b-1)),
               (0,-3,0):asc(Y,-1)}
            for k in range(y):
                for p,v in atriples(j,0,k).items():
                    D[p]=aadd(D.get(p,{}),asc(v,-1))
            return D
        assert h==-1 and min(x,y)>=0,(j,x,y,h)
        return atriples(j,x,y)
    if min(x,y)>=0:return {(0,0,0):angular_poly(j,x,y)}
    assert min(x,y)==-1
    if x==y==-1:return {(0,-1,0):{(0,0,1):R(1)},(0,0,-1):{(0,0,2):R(1)}}
    if x==-1:
        return {(0,-1,0):{(0,0,1):R(1)},(0,0,0):asc(aadd(*(angular_poly(j,0,i)for i in range(y))),-1)}
    return {(0,0,-1):{(0,0,2):R(1)},(0,0,0):asc(aadd(*(ang(j,i)for i in range(x))),-1)}
@lru_cache(None)
def entries(j,x,y,h):
    a=x+int(j!=2);d=y+int(j!=1)
    T=[]
    for (h0,h1,h2),Y in general(j,a,d,h).items():
        for (du,dz,l),v in Y.items():
            T.append(((int(j!=0),1+int(j==0),dz+h0,h0,0,0),(du+h0,int(j!=0)+h0,h1,h2,-2),4*l,sc0(v*Q(4)**h0)))
    return T
def spread(Y,j):
    T={}
    for (P,(i,x,y,r,rho,h),G),v in Y.items():
        for U,V,idx,w in entries(j,x,y,h):
            k=add(P,U)+add(V,(0,r,0,0,rho)),idx+i,G
            addterm(T,k,v*w)
    return {k:v for k,v in T.items()if v.length()}

def atriples(j,x,y):
    # Return L times shifted powers of the conditional moments.
    a,c=[v*b for v in slopes(j)]
    I=ang(j,0)
    J={(0,0,basis(j).index(1)):R(1)}if a else {}
    K={(0,0,basis(j).index(2)):R(1)}if c else {}
    def sc(Y,d=R(1)):
        return {k:asc(v,d)for k,v in Y.items()}
    def mm(Y):return {k:am(v)for k,v in Y.items()}
    def plus(*terms):
        return {k:aadd(*(t.get(k,{})for t in terms))for k in set().union(*(t.keys()for t in terms))}
    def d2(Y):return {k:ad0(ad0(v))for k,v in Y.items()}
    # key = power on 4u(1-u)z(1-z), u-z, 1-u-z
    Y={(-1,0,0):asc(I,(2*b+a+c)/(2*b-1)),
       (-1,-1,0):asc(am(J),-a/(2*b-1)),
       (-1,0,-1):asc(aadd(K,asc(am(K),-1)),-c/(2*b-1))}
    L=[Y,plus(mm(Y),{(0,-1,0):asc(J,a/(2*b-1)),(0,0,-1):asc(K,-c/(2*b-1))})]
    for i in range(2,x+y+1):
        L.append(plus(sc(mm(L[-1]),2),sc(d2(L[-2]),-1),{(0,0,0):asc(ang(j,i-2),-1)}))
    return plus(*(sc(L[x+i],sign(i)*comb(y,i))for i in range(y+1)))

def boxwork(c,group):
    t=time.time()
    tag='b'+c+group
    T=None
    for j in range(3):
        if path(tag,j).exists():continue
        flip=int(group=='q')
        if T is None:
            T=initial(ordinary(c,group),flip)
            print('reduced',tag,summary(T),time.time()-t,flush=True)
        E=BoxAll(j,flip)
        W=spread(T,j)
        print('spread',tag,j,summary(W),time.time()-t,flush=True)
        process(E,W,tag,j)
        E.clear()
        print('finished',tag,j,time.time()-t,flush=True)
if __name__=='__main__':
    for name in sys.argv[1:]or ['FFFq']:
        boxwork(name[:3],name[3:])

