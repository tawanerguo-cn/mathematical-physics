"""Weights of the p-pole amplitudes on cuts 0 and 2."""
from v20rvjet_pc import *
from v20rvjet_astage import path,stash,readstash
from v20rvjet_bwsolve import m as mm

@lru_cache(None)
def gram_p(j,p):
    a,c=slopes_m(j)
    X,Y,Z=map(basis_vec,range(3))
    k=1/(2*b-1)
    R0={(-1,0,0):scale(act(a+c,X,2*b),k),
        (-1,-1,0):scale(act(a,mm(Y)),-k),
        (-1,0,-1):scale(act(c,plus(Z,scale(mm(Z),-1))),-k)}
    assert p in (0,1)
    if p:
        R0={k0:plus(V,scale(mm(V),-1))for k0,V in R0.items()}
        R0[0,-1,0]=scale(act(a,Y),-k)
        R0[0,0,-1]=scale(act(c,Z),k)
    V={}
    for (g,h0,h1),D in R0.items():
        for F in D:
            for (u,w,r),q in F.items():
                if q:put(V,(u+g,g,w+g,g,h0,h1,sel(j).index(r)),q*Q(4)**g)
    return V
def raw_weight(i,j):
    n,Gn=norm();h,l,dim=dimensions(i,j)
    D={}
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,H,cf in last(i,2 if j else 0):
        assert H=='p' and q==x==z==eta==0 and w==-1 and g==1
        y+=1;r+=1-j;x+=j
        if i==0:
            f-=A;v-=1
            u,G,T=zero_eik(nu,eta,A)
            assert list(T)==[(-1,0,0)]
            r-=1
            T0=[((0,)*5,0,next(iter(T.values())))]
            v+=1
        else:
            u,G,T=two_eik(nu,eta,A)
            T0=[(dl,(0,1,5).index(k),a)for (dl,k),a in T.items()]
        pref=-cf*n*u
        # t,1-t,u,1-u,rho ; 1-y is (omega-w)*(1-t)/rho.
        power=(p+x-2,f+y+r+v-2,0,x,-2-y-r-x-v+1+2)
        for (du,dU,dw,dW,a,c,z0),q0 in gram_p(j,p).items():
            pw=add(power,(0,0,du,dU,0))
            for dl,k,f0 in T0:
                P=add(pw,dl)+(0,y+dw,r+dW,a,c,-1)
                idx=z0*h*l+k
                addterm(D,(P,idx,combine(Gn,G)),cv(pref*q0*f0))
    return {k:v for k,v in D.items()if v.length()}
def reduce_p(i,j):
    E=PEuler(i,j)
    h,l,n=dimensions(i,j)
    T=compact(raw_weight(i,j),0)
    print(i,j,'input',summary(T),flush=True)
    S={}
    for (p,k,g),x in T.items():
        for (key,y),v in E.reduce(p[6:],k//l).items():
            addterm(S,(add((*p[:6],0),y),l*key+k%l,g),x*v)
    W=compact(S,1)
    print('post w',summary(W),flush=True)
    Y=grouped(1,E,W)
    Z=grouped(2,E,Y)
    E.clear()
    stash(f'pc{i}',j,Z)
if __name__=='__main__':
    for i,j in [(0,0),(2,0),(2,1),(0,1)]:
        reduce_p(i,j)

