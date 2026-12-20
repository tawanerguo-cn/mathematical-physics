"""Gram-weighted ordinary 0137 boxes after pentagon reduction."""
from v20rvjet_astage import *
from v20rvjet_afinal import table,compute
from v20jpent_boxinput import boxinput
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
@lru_cache(None)
def coefficient(v):
    w=s.cancel(s.sympify(v));b0=s.Symbol('b')
    def poly(z):return Poly([Q(str(q))for q in s.Poly(z,b0).all_coeffs()[::-1]])
    n,d=w.as_numer_denom()
    return R(poly(n),poly(d))

def pentweights(E,j):
    T={};n,Gn=norm()
    for A,nu,(r,q,p,z,y,x,w,h),op in boxinput(j,E):
        g,G,K=atoms(A,nu[::-1]);G=combine(Gn,G)
        U=coefficient(op)*g*n*sign(h)
        a=x+int(j!=2);d=y+int(j!=1);c=z+int(j!=0)
        L=atriples(j,a,d)if h==-1 else {(0,0,0):angular_poly(j,a,d)}
        for (h0,h1,h2),Y in L.items():
            base0=(1+q+r+c+2*h,1+p+a+d+w+2*h,r+h0,q+h0,0)
            V=-2-a-d-c-w-2*h
            for (du,dz,l),v in Y.items():
                weight=U*v*Q(4)**h0
                for P,i,q0 in K:
                    key=(add(base0,add(P,(0,0,dz,0,0)))+(0,du+h0,c+h0,h1,h2,V),4*l+i,G)
                    addterm(T,key,cv(weight*q0))
    return {k:v for k,v in T.items() if v.length()}

if __name__=='__main__':
    for selector in sys.argv[1:]or ['7','14']:
        E=int(selector)if selector!='both'else None
        tag='pcut'+selector
        t=time.time();V=[]
        for j in range(3):
            if not path(tag,j).exists():
                W=pentweights(E,j);Q0=BoxEuler(j)
                print('pentagon',tag,j,len(W),'elapsed',time.time()-t,flush=True)
                process(Q0,W,tag,j)
                Q0.clear()
            d=compute(tag,j,table(j))
            V.append(d)
            print(j,{i:v.evalf(16)for i,v in d.items()},flush=True)
        save(tag,merge(*V))
        print('elapsed',time.time()-t,flush=True)
