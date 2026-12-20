"""Mixed ray F=tau F0. Integrate the scaled endpoint first and combine loop graphs."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_mix import *
from v20backm4_soft import encode
from v20rvjet_rat import gamma,combine,R,b,norm,put,reg,poch
from math import factorial
from itertools import permutations
from flint import fmpq_poly as Poly
val={3:(1,'D'),5:(1,'y'),6:(1,'r'),9:(2,'yr/D'),10:(0,'D'),12:(0,'y'),7:(1,'P'),11:(0,'D'),13:(0,'y'),14:(0,'1'),15:(0,'1')}
@cache
def classify(M,w):
    N=len(M);n=N-int(bool(w[-1]))
    assert not any(w[:n])
    W={};V=['0']*n
    for i,j in combinations(range(N),2):
        s=M[i]^M[j]
        if s not in val:continue
        f,q=val[s]
        if w[i]+w[j]+f>1:continue
        if w[j]:V[i]=q
        else:W[i,j]=q
    def key(p):
        return tuple((i,j,W[a])for i,j in combinations(range(n),2)if (a:=tuple(sorted((p[i],p[j]))))in W)
    d,p=min((key(p),p)for p in permutations(range(n)))
    return (n,d),tuple(V[i]for i in p),p
@cache
def factor(N,n,dmax,m):
    L=N-2;K=n-2
    return poch(L-dmax,-1)*poch(L-m,-1)/(poch(L,-1)*poch(K,-1))*(factorial(m-1)if m else 1)
def data():
    T=defaultdict(dict)
    for i,q,c,f,M,v,dmax,Y in moments():
        if f!=1:continue
        rev=bool(v[0])
        if rev:M=M[::-1];v=v[::-1]
        (n,key),V,p=classify(tuple(M),tuple(v))
        N=len(M)
        for nu,j,r,y,d,z,t in Y:
            if rev:nu=nu[::-1]
            m=nu[-1]+1 if n<N else 0
            u=tuple(nu[i]for i in p)
            put(T[n,key],(c,r,y,d,z,u,V,m),factor(N,n,dmax,m)*b**j*Q(t))
    return {key:{k:v for k,v in B.items()if v}for key,B in T.items()}
def inspect():
    T=data()
    for key,D in sorted(T.items()):
        print(key,len(D),Counter((V,m)for (c,r,y,d,z,u,V,m),q in D.items()))

def symmetric():
    table=defaultdict(dict)
    labels={'0':'0','1':'1','D':'y','y':'D','P':'P','r':'r'}
    for (n,W),D in data().items():
        all0=[]
        for rev in (False,True):
            for p in permutations(range(n)):
                V=tuple(sorted((min(p[i],p[j]),max(p[i],p[j]),labels[t]if rev else t)for i,j,t in W))
                all0.append((V,rev,p))
        W0=min(t[0]for t in all0)
        match=[(r,p)for V,r,p in all0 if V==W0]
        for rev,p in match:
            for (c,r,y,d,z,u,T,m),q in D.items():
                aa=tuple(u[p.index(j)]for j in range(n))
                bb=tuple(labels[T[p.index(j)]]if rev else T[p.index(j)]for j in range(n))
                put(table[n,W0],(c,r,d if rev else y,y if rev else d,z,aa,bb,m),q/len(match))
    return {key:{k:v for k,v in B.items()if v}for key,B in table.items()}
def grouped():
    table=symmetric()
    for (n,key),D in sorted(table.items()):
        P=Ctx.get(('b','y','r',*('z'+str(i)for i in range(n-1))))
        B,Y,R,*Z=P.gens()
        Z.append(1-sum(Z))
        dct={'0':P.constant(0),'1':P.constant(1),'y':Y,'D':1-Y,'r':R,'P':1+R}
        def cv(f):return P.from_dict({(i,)+(0,)*(n+1):t for i,t in enumerate(f.coeffs())if t})
        for col in sorted(set(k[0]for k in D)):
            G={k[1:]:q for k,q in D.items()if k[0]==col}
            common=[min(k[i]for k in G)for i in range(4)]
            den=Poly([1]);Vs={}
            for k,q in G.items():
                den=den*(q.v//den.gcd(q.v))
                if k[-1]:
                    assert k[-1]==1
                    V=k[-2]
                    Vs[V]=sum(dct[c]*x for c,x in zip(V,Z))
            T=P.constant(0)
            for (r,y,d,z,u,V,m),q in G.items():
                p=cv(q.u*(den//q.v))
                for j,t0 in Vs.items():
                    if j!=V:p*=t0
                for x,j in zip(Z,u):p*=x**j
                for j,h,x in zip((r,y,d,z),common,(R,Y,1-Y,1+R)):p*=x**(j-h)
                T+=p
            if not T:continue
            H={}
            for j,x in Vs.items():
                p,q=divmod(T,x)
                if q:H[j]=x
                else:T=p
            for i,x in enumerate((R,Y,1-Y,1+R)):
                while True:
                    p,q=divmod(T,x)
                    if q:break
                    T=p;common[i]+=1
            yield n,key,col,tuple(common),den,T,H

def report():
    for n,key,c,k,d,T,H in grouped():
        print(n,''.join(v for _,_,v in key),c,k,str(d),len(T),list(H))
if __name__=='__main__':report()
