"""Tensor insertions at positive N. The two Gaussian recurrences are unchanged."""
import v20endFAang as G
import v20endFApoleang as H
from v20endFAang import (b,Q,rf,one,zero0,clean,lru_cache,defaultdict,comb,Ctx,addt)
from v20rfamix_base import rows,denominator,results
from time import perf_counter

class Prefix:
    def __truediv__(self,k):
        return results/k.replace('v20endFA','v20rfamix')
target=Prefix()

@lru_cache(None)
def ang(m,e,n):
    if (m,e)!=(1,1)or n>=0:return G.ang(m,e,n)
    W=defaultdict(zero0)
    addt(W,ang(1,1,n+1),t=1)
    addt(W,ang(0,1,n+1),u=1)
    addt(W,ang(1,0,n+1),v=1)
    return clean(W)

@lru_cache(None)
def gaussian(k,D):
    a,g,e,f,l=D
    T=defaultdict(zero0)
    for (t0,y0,r0,d,j,q,L),v in G.contract(g,f,l).items():
        n=k+1-L
        gam=b*rf(1-b,n-1) if n>0 else -one/rf(n-b,-n)
        for (i,x,p,c,z,g0,g1),w in ang(-a-d,-e-j,n).items():
            ex=(x+t0,p-t0-y0,c+r0-n,z,g0,g1,
                n-2,1-L-n,0,-r0-q,1-n,q+n-L-2,-1-L,0,0,0,1-n)
            T[i,ex]+=v*w*gam
    return clean(T)

@lru_cache(None)
def contract(case,f,l):
    from math import factorial as fac
    R=Ctx.get(('D','E','r','c','L'))
    D,E,r,c,L=R.gens()
    B,G=(E,1)if case else (1,E)
    H0=(D+B-G)/2
    U=D-2*c*(D+r*H0)
    V=B-2*c*(H0+r*B)
    W=R.constant(0)
    for q in range(min(f,l)+1):
        for p in range((f-q)//2+1):
            for k in range((l-q)//2+1):
                F=f-q-2*p
                J=l-q-2*k
                d=fac(f)*fac(l)//(2**(p+k)*fac(p)*fac(k)*fac(q)*fac(F)*fac(J))
                W+=d*(2*L)**(p+k+q)*H0**q*D**p*B**k*U**F*V**J
    v=tuple((tuple(map(int,t)),c0)for t,c0 in W.terms())
    if f+l<=3:assert v==H.contract(case,f,l)
    return v

def high(tag):
    for I,J,l,V in rows(tag,False):
        if I[:2]==(7,13)and 15 in I:yield len(I)-2,J,l,V

@lru_cache(1)
def blocks(color):
    T=defaultdict(zero0)
    for tag in ('plain','S','J'):
        inv=one/denominator(tag,b)
        for k,J,l,V in high(tag):
            for c,j,X,D,n,q in V:
                if c==color:T[k,J,l,X,D]+=Q(n,q)*b**j*inv
    return clean(T)

def initial(index,color):
    R=defaultdict(zero0)
    V=defaultdict(zero0)
    for (k,J,l,X,D),v in blocks(color).items():
        if min(D[1],D[4])<0:
            for E,z in H.divide(D,int(D[4]<0)):V[k,J,l,X,E]+=v*z
        else:V[k,J,l,X,D]+=v
    V=clean(V)
    for (k,J,l,(x,y,r,s),D),v in V.items():
        for (i,K),z in gaussian(k,D).items():
            ex=list(K)
            ex[0]+=x+2
            ex[1]-=x+r+5
            ex[2]+=y+2
            ex[7]+=y+2
            ex[12]+=s+1
            ex[13]-=J.count(13)
            ex[14]-=J.count(7)
            ex[15]-=5+l
            R[i,tuple(ex)]+=v*z
    return clean(R),len(V)

def raw(case,color):
    out=defaultdict(zero0)
    swap,orient=divmod(case,2)
    for (k,J,ell,X,D),v in blocks(color).items():
        if D[1+3*orient]!=-1:continue
        assert 7 not in J
        a,g,e,f,l=D
        if (e<0)!=bool(swap):continue
        M=X[2]+1 if orient else X[0]+2
        N=X[1]+2
        O=X[3]+1
        L0=l if not orient else g
        for (i,z,r0,h0,L),w in contract(orient,L0,f):
            n=k+2-L
            g0=v*w*rf(1-b,n-1)
            xx=M-1
            rr=N-k-2
            ss=O-2*L-h0
            r=r0+k+1-(n-1)
            x=1-n
            sp=L-1+h0
            G0=-k+L
            H0=k-2*L-h0
            tau=n-2
            assert ss>=0
            for (state,X0,P0,A0,Q0,V0,M0),coeff in H.angular(case,-a-i,e+z,n).items():
                for j0 in range(ss+1):
                    o=ss-j0
                    key=(1+xx+x+X0+j0,2+rr+r+sp+G0+H0-5-ell-len(J)+P0+o,
                         rr+r+P0,j0,A0,0,1+rr+r,-1+r+tau,-tau+j0,
                         sp+o,-2-xx-j0,-r-G0-H0,H0,G0,-5-ell,-len(J),Q0,V0,M0)
                    out[state,key]+=g0*coeff*comb(ss,j0)
    return clean(out)

def core(color):
    import v20endFAred as R
    import v20endFAtransport as T
    R.initial_rows=initial
    R.results=T.results=target
    R.red1(62,color)
    return T.integrate(62,color)

def harmonic(case,color,show=False):
    import v20endFApoly as A
    import v20endFAvert as B
    import v20endFAhor as C
    import v20endFAword as D
    import v20endFApoleexact as E
    A.results=B.results=C.results=D.results=E.results=target
    idx=763
    import gc
    for name,op in (('pole',A.evaluate4),('vert',B.run),('hor',C.runh),
                    ('word',D.formwords),('poleexact',E.run)):
        if (target/f'v20endFA{name}_{idx}_{case}_{color}.json').exists():continue
        if name=='pole':op(idx,case,color,show=show,supplied=raw(case,color))
        else:op(idx,case,color)
        gc.collect()

if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        i,c=map(int,arg.split(','))
        if i==-1:core(c)
        else:harmonic(i,c)
