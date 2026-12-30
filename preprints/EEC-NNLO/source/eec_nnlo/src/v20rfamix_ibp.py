"""N=1 fixed-cut certificates for J7 and s^-1 at A=T=W=0."""
from v20rfamix_master import *
from functools import lru_cache

@lru_cache(None)
def system(i):
    F=1+(1-x)*u+s*(1+u)**i
    p,L,a,t=angular(1,i,reg)
    D=[]
    basis=[]
    for j in range(3):
        for m in (1,s,x):
            for k in range(3):
                f=m*u**k
                if j==0:
                    P=(p*f+s*sy.diff(f,s))*F+b*f*s*(1+u)**i
                elif j==1:
                    P=((a+1)*f+x*sy.diff(f,x))*F-b*x*u*f
                else:
                    P=(((1+u)*b+u*(b if not i else 1))*f+u*(1+u)*sy.diff(f,u))*F
                    P+=b*u*(1+u)*(1-x+i*s)*f
                D.append(sy.Poly(P,x,s,u).as_dict())
                basis.append((j,f))
    D.append(sy.Poly(-s**2*(1+u)**i,x,s,u).as_dict())
    basis.append((3,sy.S.One))
    keys=sorted({k for d in D for k in d})
    M=sy.Matrix([[p.get(k,0)for p in D]for k in keys])
    return basis,keys,M
def jsource(i,c):
    _,C,P=sources(c)
    F=1+(1-x)*u+s*(1+u)**i
    return -(2+3*b-reg)*C*F*(1+u)**(1-i)+b*x*sum(w*(1+u)**k for k,w in P[i].items())
def jsolve(i,c):
    basis,keys,M=system(i)
    rhs=sy.Poly(jsource(i,c),x,s,u).as_dict()
    assert not set(rhs)-set(keys)
    W=sy.Matrix([rhs.get(k,0)for k in keys])
    aug=M.row_join(W)
    D,piv=aug.to_DM().rref()
    D=D.to_Matrix()
    assert len(basis)not in piv,piv
    sol=[0,0,0,0]
    for h,g in enumerate(piv):
        j,f=basis[g]
        sol[j]+=f*D[h,-1]
    sol=tuple(sy.factor(a)for a in sol)
    assert not sy.cancel(sol[3]-jet(1,c,i)),(sol[3],jet(1,c,i))
    return sol
if __name__=='__main__':
    for i in (0,1):
        for c in (0,1):
            sol=jsolve(i,c)
            print(i,c,*map(str,sol),sep='\n',flush=True)
