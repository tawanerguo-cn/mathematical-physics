"""Additional positive maps for the RV11 pentagons without external full mass."""
from v20rmvglobal_reduce import *
from v20rmvglobal_short import read
def normalized(N,I):
    if I[0]==0:return N
    assert I==(1,2,3,4)and N[1]==8
    return tuple(N[-1]^x for x in reversed(N))
def split4(r,fix=2,variant=0):
    N,I,R,B=[tuple(r[x])for x in ('N','I','R','B')]
    N=normalized(N,I)
    assert N[-2:]==(7,15)and len(N)==5 and 7 not in B
    i,j,k=[(N[d+1]^N[d]).bit_length()-1 for d in range(3)]
    g=iter(a)
    Q=[one if h==fix else next(g)for h in range(5)]
    X,Y,H,U,V=Q
    l=next(g)
    x=X+U;r=H+V
    eng={i:x,j:Y,k:r}
    energy={i:X,j:Y,k:H}
    T=X+Y+H;S=x+Y+r
    L=T+(1+l)*V
    W=[*Q,x,r,S,L,l,1+l]
    W.extend(sum(eng[j]for j in range(3)if z>>j&1)for z in R)
    P,U,V=(energy[0],energy[1],energy[2])
    z={}
    for m in B:
        u=next(g);W.append(u)
        z[m]=1+u
    A=P*z.get(5,1)+U*z.get(6,1)
    D=A+V*z.get(5,1)*z.get(6,1)
    W.extend((A,D))
    return fact_all(W)
def merged4(r,fix=2,variant=0):
    N,I,R,B=[tuple(r[x])for x in ('N','I','R','B')]
    N=normalized(N,I)
    assert N[-2:]==(7,15)and len(N)==5 and 7 not in B
    i,j,k=[(N[d+1]^N[d]).bit_length()-1 for d in range(3)]
    g=iter(a)
    e=[one if h==fix else next(g)for h in range(3)]
    X,Y,c=next(g),next(g),next(g)
    x,y,r=[e[v]for v in (i,j,k)]
    W=[x,y,r,X,Y,c,x+y+r,1+Y+c*(1+X),x+y+r+Y*(y+r)+c*X*r]
    W.extend(sum(e[j]for j in range(3)if z>>j&1)for z in R)
    D={(1<<i)|(1<<j):1+X,(1<<i)|(1<<k):one,(1<<k)|(1<<j):1+Y}
    for m in B:
        u=next(g);W.append(u)
        if variant:
            W.append(D[m]);D[m]*=1+u
        else:D[m]+=u
    P,Q,F=D[3],D[5],D[6]
    x,y,r=e;A=x*Q+y*F;D=P*A+r*Q*F
    W.extend((A,D))
    return fact_all(W)
def run():
    guard(840)
    T=read('short');G=read('euler')['entries'];out={}
    for i,r in enumerate(T):
        if str(i)not in G or not G[str(i)][0]['euler']:continue
        if len(r['I'])!=4 or 7 in r['B']:continue
        before=time.time();M=(0,1,0)
        for method,func,L,R in [('split4',split4,(2,0,1,3,4),(0,)),('merged4',merged4,(2,0,1),(0,1))]:
            for j,w in product(L,R):
                F=func(r,j,w)
                p=paths(F,len(r['plan']['path']),target=M)
                if p:
                    out[i]=dict(**p,method=method,fix=j,variant=w)
                    break
            if i in out:break
        print(i,len(cache),round(time.time()-before,1),out.get(i,{}).get("path"),flush=True)
        save('alternates',out)
if __name__=='__main__':run()
