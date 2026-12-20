"""Try positive split coordinates for RV11 three-line internal chains."""
from v20rmvglobal_alt import *
def shift3(r,fix=2,style=0):
    N,I,R,B=[tuple(r[x])for x in ('N','I','R','B')]
    if I[0]:
        N=tuple(N[-1]^x for x in reversed(N));I=(0,1,2)
    assert N[0]==0 and len(I)==3
    g=iter(a);unit=one
    if N[2]==7:
        assert 7 not in B and N[3:]==(15,)
        first=N[1].bit_count()==1
        i=(N[1] if first else 7-N[1]).bit_length()-1
        assert i in (0,1)
        X,Y,R0,U=[unit if j==fix else next(g)for j in range(4)]
        l=next(g)
        E=(X+U,Y,R0)if i==0 else (Y,X+U,R0)
        T=X+Y+R0;S=T+U
        L=T if first else T+(1+l)*U
        W=[X,Y,R0,U,l,1+l,X+U,L,S]
        q={}
        for m in B:
            z=next(g);W.append(z)
            q[m]=z+1
        X0,Y0=(X,Y)if not i else(Y,X)
        A=X0*q.get(5,1)+Y0*q.get(6,1)
        D=A+R0*q.get(5,1)*q.get(6,1)
    else:
        assert N[2]in (5,6)
        E=tuple(unit if j==fix else next(g)for j in range(3));x,y,r0=E
        A0=[unit if j==style%3 else next(g)for j in range(3)]
        W=[*E,*A0,sum(E),sum(A0)]
        X=lambda m:sum((u for i,u in enumerate(E)if m>>i&1),0*one)
        W.extend([sum(A0[i]*X(k^N[i])for i in range(3))for k in N[3:]])
        Z={m:next(g)for m in B};W.extend(Z.values())
        P=Z.get(7,0);U=Z.get(5,0)+P+int(N[2]==5);V=Z.get(6,0)+P+int(N[2]==6)
        A=x*U+y*V;D=P*A+r0*U*V
    W.extend(sum(E[j]for j in range(3)if z>>j&1)for z in R)
    W.extend((A,D))
    return fact_all(W)
def run3():
    guard(825)
    T=read('short');G=read('euler')['entries'];out={}
    for i,r in enumerate(T):
        if str(i)not in G or not G[str(i)][0]['euler']:continue
        if len(r['I'])!=3:continue
        t=time.time()
        for j,s in product((2,0,1),(0,1,2)):
            F=shift3(r,j,s)
            w=paths(F,len(r['plan']['path']),target=(0,1,0))
            if w:
                out[i]=dict(**w,method='shift3',fix=j,variant=s)
                break
        print(i,len(cache),round(time.time()-t,2),out.get(i,{}).get('path'),flush=True)
        save('triangle',out)
if __name__=='__main__':run3()
