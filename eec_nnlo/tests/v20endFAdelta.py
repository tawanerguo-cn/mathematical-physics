"""Diagnostic check of Taylor endpoints against the direct reduction."""
from v20endFApoly import *
def check():
    Z,S,keys=systems(1,False)
    L=S[0][0][0]
    R=Reduction(L,cap-1)
    U=Layer(L,(1,4,0,2))
    C,A,T=U.output
    V=U.engine
    for j in range(L.n):
        for i in range(L.s):
            for p in (range(-4,4) if i==0 else range(-4,0)):
                M=U.M.reduce({(i,p):(V.unit[1],{j:V.one})})
                D=V.empty
                for h,z in M.items():D=V.merge(D,V.action(z,U.proj[h],False))
                W=R.red(i,p)
                for r in range(L.E.ncols()):
                    items=[(k,Mat0[j,r],d)for (d,k),Mat0 in W.items()if Mat0[j,r]]
                    m=tuple(min(x)for x in zip(D[0],*(d for k,y,d in items)))
                    def term(d):
                        return prod((a**(k-x)for a,k,x in zip(A,d,m)if k!=x),start=V.one)
                    f=D[1].get(r,0)*term(D[0])-sum(V.b**k*y*term(d)for k,y,d in items)
                    if f:print('delta',j,i,p,r,str(f)[:120])
    print('done')
if __name__=='__main__':check()
