"""Contraction i=1 of N=013715 in the three primary colour sectors."""
from functools import lru_cache
from v20rvjet_iweight import *
from v20jpent_full import fullterms,primitive,families
from v20rvjet_lambda import hyper,lam,rational,base,mix,shift
from v20rvjet_ifinal import grab
from collections import Counter
from v20input import results

def low():
    return [(c,E) for c,E in families()if all(not primitive(c,E,j)[1]for j in range(3))]
@lru_cache(None)
def alpha(nu,eta,A,g):
    if A==1-eta+g and (not eta or nu==(0,0,0)):return j1(nu,eta,g)
    a,i,k=nu
    assert A==0 and g==0 and a==0
    r,G=gamma(((A,-1),(1,1),(2+i+k,1)),((3+i+k,2),))
    if not eta:
        assert i==k==0
        return r,G,lam(0,1,1)
    assert eta==1 and i+k==1
    # H_{1+n+2b,-b} where n=i+k. Differentiate in z and integrate
    # by parts in lambda, including both endpoint contributions.
    n=i+k
    V=hyper(0,1,n)
    def moment(j,l):
        args=[]
        for (w,e),(a,d)in V.items():
            assert not e
            L=rational(j,l,w)
            args += [shift(L[0],c=a),shift(L[1],c=d)]
        return mix(*args)
    def end():
        return mix(*(mix(shift(g1[0],times(Rm,-w),a),shift(g1[1],times(Rm,-w),d))
                     for (w,e),(a,d)in V.items()))
    H=end()if k==0 else shift(base(0),c=-(1+n+2*b)/b)
    H=mix(H,shift(moment(0,0),c=k-i))
    for j in range(k+1):H=mix(H,shift(moment(i+j,1),T,b*sign(j)*comb(k,j)))
    return r,G,shift(H,times(R0,-1),-(2+n+2*b)/(1+n+b))

@lru_cache(None)
def ang(j,f,g):
    if f>=-1:return (invgram if g else moment)(j,f)
    assert f==-2
    a,c,*u=slope_i(j);a*=b;c*=b
    if g:
        return qm(plus(mm(invgram(j,-1),2),qm(invgram(j,0),-1),dmul(qm(ang(j,-2,0),-1))),i=-2)
    X=moment(j,-1)
    return qm(plus(mm(X,2*b+2*a-1),qm(X,c,i=2),qm(ix(0),-(2*b+a+c)),
                   qm(ix(2),c,j=1)),1/(a-1),i=-2)
@lru_cache(None)
def angular(j,f,q,g):
    assert q>=0
    return plus(*(qm(ang(j,f+k,g),sign(k)*comb(q,k)) for k in range(q+1)))
def leaf(color,E,j):
    n,Gn=norm()
    for pw,nu,eta,A,val in fullterms(color,E,1,2-j):
        p,q,f,x,y,r,v,w,d,g=map(int,pw);nu=tuple(map(int,nu))
        assert w==d==0
        h,H,L=alpha(nu,eta,A,g)
        y0=y+int(j!=1);x0=x+int(j!=2);r0=r+int(j!=0)
        power=(1+q+f+r0-2*g,1+p+x0+y0+v-2*g,-g,r0-g,-2-r0-x0-y0-v+2*g)
        coeff=n*h*val*Q(-1,4)**g
        yield power,x0,y0,v,f,q,g,combine(Gn,H),coeff,L
def weight(color,E,j,extra=0):
    D={}
    for power,x0,y0,v,f,q,g,G,coeff,L in leaf(color,E,j):
        for (i,k,h0,h1,l),a in angular(j,f,q,g).items():
            ww=coeff*a
            for (d,u),w in L.items():
                e=add(power,add(d,(0,0,i,0,0)))+(0,k+x0-g,y0-g,h0,h1,v)
                addterm(D,(e,l*6+u,G),cv(w*ww*b**extra))
    return D
def explore():
    for c,E in low():
        V=[]
        for j in range(3):
            S=Counter()
            for power,x0,y0,v,f,q,g,G,coeff,L in leaf(c,E,j):
                a=angular(j,f,q,g)
                S[coeff.val()+min(u.val()for u in a.values())+min(w.val()for w in L.values())]+=1
            V.append(min(S))
        print(c,E,V,flush=True)
if __name__=='__main__':explore()
