"""Merged external mass combined with a split of the energy variables."""
from v20rmvglobal_alt import *
def merged7(r,fix=2,style=0):
    N,I,R,B=[tuple(r[x])for x in ('N','I','R','B')]
    assert N[-2:]==(7,15)and len(N)==5 and 7 in B and not R
    i,j,k=[(N[d+1]^N[d]).bit_length()-1 for d in range(3)]
    g=iter(a)
    X,Y,T,U,V=[one if j==fix else next(g)for j in range(5)]
    c=next(g);s=next(g);J=1+s
    if style%2:U*=X
    if (style//2)%2:V*=T
    x=X+U;r=T+V;y=Y;S=x+y+r
    W=[x,r,y,S,X,Y,T,U,V,c,s,J]
    ch=style//4
    if ch==0:
        H=X+J*U+c*(T+J*V)
        L=S*X+J*U*(y+r)+c*J*V*r
    elif ch==1:
        H=1+c
        K=X+J*U;M=T+J*V
        W.extend((K,M))
        L=(S*X+J*U*(y+r))*M+c*K*J*V*r
    elif ch==2:
        H=X+J*U+c*(T+J*V)*X
        L=S*X+J*U*(y+r)+c*J*V*r*X
    elif ch==3:
        H=T*(X+J*U)+c*(T+J*V)*X
        L=T*(S*X+J*U*(y+r))+c*J*V*r*X
    elif ch==4:
        H=(1+c)*(X+J*U)
        M=T+J*V
        W.append(M)
        L=(S*X+J*U*(y+r))*M+c*J*V*r
    else:raise ValueError
    W.extend((H,L))
    E={i:X,j:Y,k:T}
    z={}
    for m in B:
        if m==7:continue
        u=next(g);W.append(u);z[m]=1+u
    U=z.get(5,1);V=z.get(6,1)
    A=E[0]*U+E[1]*V;D=A+E[2]*U*V
    W.extend((A,D))
    return fact_all(W)
def run7():
    guard(790)
    T=read('short');G=read('euler')['entries'];out={}
    for i,r in enumerate(T):
        if str(i)not in G or not G[str(i)][0]['euler']:continue
        if len(r['I'])!=4 or 7 not in r['B']:continue
        t=time.time()
        for s,j in product((0,3,1,2,12,15,4,5,6,7),(2,0,1)):
            F=merged7(r,j,s)
            w=paths(F,len(r['plan']['path']),target=(0,1,0))
            if w:
                out[i]=dict(**w,method='merged7',fix=j,variant=s)
                break
            if i==90:print('trial',s,j,len(cache),round(time.time()-t,3),flush=True)
        print(i,len(cache),round(time.time()-t,2),out.get(i,{}).get('path'),flush=True)
        save('merged7',out)
if __name__=='__main__':run7()
