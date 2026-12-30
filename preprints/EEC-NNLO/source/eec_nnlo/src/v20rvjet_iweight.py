"""Projection of pinched 013715, triangle i=1, in the unreversed pair chart."""
from v20rvjet_ireduce import *
# factors (u,w,u-w,1-u-w), final component
def qm(Y,c=1,u=0,w=0,i=0,j=0):
    return {(t+u,r+w,a+i,z+j,k):v*c for (t,r,a,z,k),v in Y.items()if v and c}
def plus(*args):
    out={}
    for D in args:
        for k,v in D.items():put(out,k,v)
    return {k:v for k,v in out.items()if v}
def mm(Y,c=1):return plus(qm(Y,c,u=1),qm(Y,c,w=1),qm(Y,-2*c,1,1))
def ix(k):return {(0,0,0,0,k):R(1)}
@lru_cache(None)
def moment(j,f):
    a,c,*_=slope_i(j);a=a*b;c=c*b
    if f==-1:return qm(ix(1),i=-1)
    if f==0:return ix(0)
    n=f-1
    X=moment(j,n)
    V=plus(mm(X,1+2*b+2*a+2*n+2*c),qm(X,-c),qm(moment(j,n-1),-a-n,i=2))
    if c:
        W=qm(ix(2),j=1)
        for l in range(n):W=plus(W,qm(moment(j,l),-1,j=2))
        V=plus(V,qm(W,c))
    return qm(V,1/(1+2*b+a+n+c))
def dmul(X):
    return plus(*(qm(X,4*sign(i+k),i+1,k+1)for i in range(2)for k in range(2)))
@lru_cache(None)
def invgram(j,f):
    # Includes d^2=4u(1-u)w(1-w).
    a,c,*_=slope_i(j);a=a*b;c=c*b
    Y=qm(ix(1),i=-1);Z=qm(ix(2),j=-1)
    if f==0:
        return qm(plus(qm(ix(0),2*b+a+c),mm(Y,-a),qm(Z,-c),mm(Z,c)),1/(2*b-1))
    if f==1:
        return plus(mm(invgram(j,0)),dmul(qm(plus(qm(Y,a),qm(Z,-c)),1/(2*b-1))))
    if f==-1:
        return qm(plus(mm(invgram(j,0),2),qm(invgram(j,1),-1),dmul(qm(Y,-1))),i=-2)
    return plus(mm(invgram(j,f-1),2),qm(invgram(j,f-2),-1,i=2),dmul(qm(moment(j,f-2),-1)))
@lru_cache(None)
def angular1(j,f,q,g):
    op=invgram if g else moment
    return plus(*(qm(op(j,i+f),sign(i)*comb(q,i))for i in range(q+1)))
def weight1(E,j):
    t=time.time()
    n,Gn=norm();D={}
    for (p,q,f,x,y,r,v,g),nu,eta,val in terms(E,1,2-j):
        h,H,L=j1(nu,eta,g)
        y0=y+int(j!=1);x0=x+int(j!=2);r0=r+int(j!=0)
        power=(1+q+f+r0-2*g,1+p+x0+y0+v-2*g,-g,r0-g,-2-r0-x0-y0-v+2*g)
        G=combine(Gn,H)
        coeff=n*h*val*Q(-1,4)**g
        for (i,k,h0,h1,l),a in angular1(j,f,q,g).items():
            ww=coeff*a
            for (d,u),w in L.items():
                e=add(power,add(d,(0,0,i,0,0)))+(0,k+x0-g,y0-g,h0,h1,v)
                addterm(D,(e,l*6+u,G),cv(w*ww))
    print('weight',E,j,summary(D),time.time()-t,flush=True)
    return D
def calculate(e,j):
    tag=f'icut{e}'
    if path(tag,j).exists():return
    E=IEuler(j)
    Y=first(E,weight1(e,j))
    A=grouped(1,E,Y)
    D=grouped(2,E,A)
    stash(tag,j,D)
    E.clear()
if __name__=='__main__':
    for j in (1,0,2):
        for e in (14,7):calculate(e,j)
