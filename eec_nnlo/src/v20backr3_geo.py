"""Tests for linear reduction of the T chart."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_form import *
from v20rhard import fullorder
from v20jetr import ring,deg,getset,pp,reduce1

def support(A,X,ang,energy=(),style=0,mode=0,fix=0):
    r=ring()
    g=r.gens()
    one=r.constant(1);z=0*one
    p,s,c,u,v,beta=g[:6]
    ids=iter(g[6:])
    ang=set(ang)
    if mode==0:x,y,o,d=p*s,s,one,one+p
    if mode==1:x,y,o,d=p*s,s,1+p,one
    if mode==2:x,y,o,d=s,p*s,1+p,one
    if mode==3:x,y,o,d=p,s,one,p+s
    H=one;J=one;Z=[]
    if 14 in ang:J+=beta;ang.remove(14)
    if A[-1]==14:
        alpha=[one,*[v*J,c*u*J][:len(A)-2],c]
        if len(A)==3 and A[1].bit_count()==2:alpha[1]=c*u*J
        G={t:one for t in (6,10,12)}
        if len(A)>2:
            if A[1].bit_count()==1:G[A[1]^14]+=v
            else:G[A[1]]+=u
            if len(A)==4:G[A[2]]+=u
    else:
        alpha=[one,*([v]if len(A)==3 else[]),c]
        G={t:(one if A[-1]==t else z)for t in (6,10,12)}
        if J!=one:
            for t in G:G[t]+=beta
    for t in sorted(ang):
        a=next(ids)
        if style&(1<<small.index(t))and G[t]:
            Z.append(G[t]);G[t]*=1+a
        else:G[t]+=a
    a,h,f=[G[t]for t in (6,10,12)]
    C={t:sum((b for j,b in enumerate((o,x,y))if t&1 and t>>(j+1)&1),z)for t in range(16)}
    L=[sum((C[b^t]*q for t,q in zip(A,alpha)),z)for b in X]
    U=(y*a+x*h)*o+(x+y)**2*f
    P0=o*a*h+(x*a+y*h)*f
    Z.extend([U,P0,sum(alpha),J,x,y,o,o+x+y,*[C[i]for i in energy],*L])
    fs=getset(Z)
    axes=tuple(i for i in range(12)if any(deg(k)[i]for k in fs))
    return fs,axes

def probe():
    for A in ((0,2,6,14),(0,4,6,14),(0,4,12,14),(0,6),(0,2,14),(0,6,14)):
        for X in [(),(15,)]:
            for ang in ((),(6,),(6,10),(6,10,12),(6,10,14)):
                good=None
                for k,m in product((0,7),[1,2,0,3]):
                    fs,axes=support(A,X,ang,(),k,m)
                    q,stats=fullorder(fs,axes,True,16,5)
                    if q is not None and (not good or q<good[0]):good=q,k,m
                print(A,X,ang,good,flush=True)
if __name__=='__main__':probe()
