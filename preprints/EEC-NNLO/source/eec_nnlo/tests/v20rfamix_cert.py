"""Rational polynomial certificates for the exceptional maximal cuts."""
import sympy as sy
from v20rfamix_master import *

def system_N(n,i,B,rho):
    F=1+(1-x)*u+s*(1+u)**i
    p=-4-n-7*B+2*rho
    a=1+3*B
    D=[]
    for ell in range(n+1):
        for d in range(n+1-ell):
            for k in range(n+2):
                f=x**ell*s**d*u**k
                P=((p+d)*F+B*s*(1+u)**i)*f
                D.append(sy.Poly(P,x,s,u).as_dict())
                P=((a+1+ell)*F-B*x*u)*f
                D.append(sy.Poly(P,x,s,u).as_dict())
                P=(((1+u)*(B+k)+u*(B if not i else 1))*F+B*u*(1+u)*(1-x+i*s))*f
                D.append(sy.Poly(P,x,s,u).as_dict())
    D.append(sy.Poly(-s**(n+1)*(1+u)**i,x,s,u).as_dict())
    return D

def verify(n,i,B,rho):
    D=system_N(n,i,B,rho)
    F=1+(1-x)*u+s*(1+u)**i
    rhs=[]
    z=1+n+3*B-rho
    for c in (0,1):
        _,C,Psi=sources(c)
        vpow=(-(1+u)**(1-i))
        rhs0=C*F*choose(z,n)*vpow**n
        if n:
            rhs0+=B*x*choose(z,n-1)*vpow**(n-1)*sum(w*(1+u)**m for m,w in Psi[i].items())
        rhs.append(sy.Poly(rhs0.subs(b,B),x,s,u).as_dict())
    keys=sorted({k for d in D+rhs for k in d})
    M=sy.MutableSparseMatrix(len(keys),len(D)+len(rhs),{})
    index={k:h for h,k in enumerate(keys)}
    for j,d in enumerate(D+rhs):
        for k,t in d.items():M[index[k],j]=t
    R,piv=M.to_DM().rref()
    h=len(D)-1
    assert max(piv)==h,(n,i,h,max(piv))
    v1=R.to_Matrix()[len(piv)-1,-2:]
    for c in (0,1):
        f=jet(n,c,i,rho).subs(b,B)
        assert v1[c]==f,(n,c,i,v1[c],f)
    return dict(n=n,i=i,shape=M.shape,rank=len(piv))

def verify_s(n,c,B,rho):
    shape=sources(c)[0]
    z=1+n+3*B-rho
    F=sy.S.Zero
    for j in (3,2):
        k=n+j-3
        if k>=0:
            F+=choose(z,k)*(1+u)**k*sum(t*u**m for m,t in shape[j,0].items())
    L=sy.Poly((u*F).subs(b,B),u)
    if not L:
        assert not alpha(n,c,rho).subs(b,B)
        return
    ac=L.nth(1)-L.nth(0)*(3*B-2)/(2*B-2)
    m0=1
    for h in range(2,L.degree()+1):
        m0*=-(h-3+2*B)/(h-3+3*B)
        ac+=L.nth(h)*m0
    t=ac
    for j in range(n):t*=(2+3*B-2*rho+j)/(5+7*B-2*rho+j)
    assert alpha(n,c,rho).subs(b,B)==t
def structure():
    from collections import Counter
    counts=Counter()
    for (j,I,J),V in inputs().items():
        if 15 not in I:continue
        for c,k,X,D,p,q in V:
            assert I in ((7,13,15),(7,13,15,15))
            if min(D[1],D[4])>=0:continue
            assert min(D[1],D[4])==-1 and max(D[1],D[4])>=0
            m=X[3]-D[1]-D[3]-D[4]
            counts[I,J,j,m]+=1
            if J==(7,)or m<0:
                assert j in (2,3)and I==(7,13,15),(I,J,j,m)
                assert (not J and m==-1)or (J==(7,)and m>=0)
    print('exceptional',sorted((k,v)for k,v in counts.items()if k[1]==(7,)or k[3]<0))
def run():
    structure()
    B=sy.Rational(-2,17)
    rho=sy.Rational(1,23)
    values=[]
    for n in range(5):
        for c in colors:verify_s(n,c,B,rho)
        for i in (0,1):
            data=verify(n,i,B,rho)
            values.append(data)
            print(data,flush=True)
    save(values)
def save(values):
    assert [(v['n'],v['i'])for v in values]==[(n,i)for n in range(5)for i in (0,1)]
    data=dict(b='-2/17',rho='1/23',cases=values)
    (ROOT/'results'/'v20rfamix_cert.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
