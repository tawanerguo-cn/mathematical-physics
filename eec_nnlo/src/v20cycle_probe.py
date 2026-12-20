from v20lastpath import *
def pols(J=0,include_z=True):
    x,y,r,s,u,v,t,a,d,c,e,w=ring().gens()
    X=1+x;A=1+a;B=1+d;T=1+t;R=1+r
    K=T+a*R
    Z=A+r*(A+B*x+B*X*A*s)
    P=1+s*A*B;E=(1+s)*X*B+u*d
    J5=x*a*a*R*B+(x+s*X*A)*a*B+T*A*(x*B+1+s*X*B)
    J13=(1+s)*X*B-d
    F=[X,A,B,T,R,K,P,E,1+s,1+u]
    if include_z:F.append(Z)
    if J in (5,13):F.append(J5 if J==5 else J13)
    return F
def paths0(F,m=(0,2,3,4,6,7,8),lim=22):
    K=getset(F)
    V=[]
    def go(K,J,order,l):
        if not J:
            bad=[]
            for i,A in enumerate(l):
                F=flags(A,order[i+1:])
                if any(h!=1 for a in F for m,h in a):bad.append((i,F))
            cost=tuple(map(len,l))
            V.append((sum(i<len(order)-1 for i,v in bad),len(bad),prod(cost),cost,order,bad))
            return
        for j in J:
            A=[f for f in K if deg(f)[j]]
            if len(A)>6 or any(deg(f)[j]>1 for f in A):continue
            if len(J)>1 and any(c<0 for f in A for a,c in f):continue
            U=reduce1(K,j)
            if not U or len(U)<=lim:go(U,J-{j},order+(j,),l+[tuple(split(f,j)for f in A)])
    go(K,set(m),(),[])
    return sorted(V)
if __name__=='__main__':
 for J in [0,13,5]:
    for z in [False,True]:
        V=paths0(pols(J,z))
        print(J,z,len(V),V[:2],flush=True)
