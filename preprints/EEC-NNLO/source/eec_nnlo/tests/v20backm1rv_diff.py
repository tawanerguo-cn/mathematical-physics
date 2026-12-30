"""Independent polynomial-simplex check of confluent divided differences."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
import v20backm1rv_face as f
from itertools import combinations,product
from math import factorial as fac,prod
from flint import fmpq as Q

def check(M,L,nu,m,y,t):
    # b = L+m : F^m is polynomial and all alpha moments are multinomials.
    b=L+m
    assert b>=1 and L>=1
    vals=(1-y,y,t,1-t,1-y*(1-t),1-y*t)
    def mon(p):return prod(x**i for x,i in zip(vals,p))
    H=[(i,j,mon(f.S[M[i]^M[j]]))for i,j in combinations(range(len(M)),2)
        if (M[i]^M[j])&1 and (M[i]^M[j])!=1]
    N=len(M)+sum(nu)
    direct=Q(0)
    for term in product(H,repeat=m):
        v=list(nu)
        for i,j,h in term:v[i]+=1;v[j]+=1
        direct+=prod(fac(i)for i in v)*prod(h for i,j,h in term)
    direct/=fac(N+2*m-1)
    # Ratio to Gamma(1-b) Gamma(1+b)^2/Gamma(1+2b).
    direct*=Q((-1)**(L-1)*fac(b-1)*fac(2*b),fac(m)*fac(b)**2)
    via=sum(mon(p)*mon(f.S[h])**b*r.u(b)/r.v(b)for h,p,r in f.loop(M,L,nu))
    assert direct==via,(M,L,nu,m,direct,via)
def main():
    all=sorted({H for e,M,_ in f.ker.routes('RV')for s,H,p in f.plans(e,M)})
    n=0
    for M in all:
        for k in range(3):
            nu=tuple((j+k)%3 for j in range(len(M)))
            L=max(1,len(M)-2-k)
            check(M,L,nu,2,Q(3,8),Q(5,13))
            n+=1
    print(len(all),n)
if __name__=='__main__':main()
