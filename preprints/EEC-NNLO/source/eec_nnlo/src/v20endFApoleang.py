"""Angular contraction and the remaining six rays when leg 3 has one pole."""
from v20endFApoles import *
from v20endFAang import (groups,rf,one,zero0,clean,b,h,Rat,cap)
from math import comb

def put(T,U,f=1,a=0,v=0,c=0,V=0,w=0,d=0):
    # c=w+v and a = u+v are evaluated after the Q recurrence.
    for (j,A,B,C,D,E,F),z in U.items():T[j,A+a,B+v,C+c,D+V,E+w,F+d]+=z*f
def state(j):
    return {(j,0,0,0,0,0,0):one}
@lru_cache(None)
def angular0(m,e,n):
    # D^(-m) E^e Q^(b-n), Q=w+dD+vE.
    T=defaultdict(zero0)
    if e:
        put(T,angular0(m,e-1,n-1),v=-1)
        put(T,angular0(m,e-1,n),-1,v=-1,w=1)
        put(T,angular0(m-1,e-1,n),-1,v=-1,d=1)
    elif m<0:
        put(T,angular0(m+1,0,n),a=-1,c=1)
        put(T,{k:z/(n-1-b)for k,z in angular0(m+1,0,n-1).items()},2*h-2*(m+1)-n+1+b,a=-1)
    elif not m:
        g=-rf(-2*b,n-1)
        g=g/rf(1-b,n-1) if n>=1 else g*rf(n-b,1-n)
        put(T,state(0),g,a=n-2,V=1-n)
    elif m==1:
        assert n>=0
        if not n:return state(1)
        put(T,angular0(0,0,n),a=1,c=-1)
        put(T,angular0(1,0,n-1),-(2*h-2-n+1+b)/(n-1-b),c=-1)
    else:
        assert m==2 and n>=0
        if n==0:
            # Divergence of e D^-1 Q^b, followed by radial recurrence.
            f=b/(1-b)
            put(T,state(0),2*b*f,a=1,c=-1)
            put(T,angular0(1,0,1),f*(3*b-1),v=2,c=-1)
            put(T,angular0(1,0,1),b,a=1)
        else:
            put(T,angular0(1,0,n),a=1,c=-1)
            put(T,{k:v/(n-1-b) for k,v in angular0(2,0,n-1).items()},
                -(2*h-4-n+1+b),c=-1)
    return clean(T)
@lru_cache(None)
def angular(case,m,e,n):
    swap,case=divmod(case,2)
    T=defaultdict(zero0)
    if swap:
        assert m<=0
        for (j,A,B,C,D,E,F),z in angular0(-e,-m,n).items():
            X0=-D-(C+E if case else A+F)
            P0=-A-B-C-D
            T[j,X0,P0,E if case else F,C,D,A]+=z
        return clean(T)
    for (j,A,B,C,D,E,F),z in angular0(m,e,n).items():
        # u=X/(1+a), v=Py. Q=1+D/v+E/u or 1/u+D/v+E.
        X0=-C-D-(E if case else A+B)
        P0=-A-D-F
        T[j,X0,P0,E if case else B,C,D,A]+=z
    return clean(T)

@lru_cache(None)
def contract(case,f,l):
    # P_A=(w-A)^2, P_B=(w-B)^2. Subtract w^2 from each P to
    # cancel the Gaussian power terms first, then contract the linear factors.
    R=Ctx.get(('D','E','r','c','L'))
    D,E,r,c,L=R.gens()
    B,G=(E,1)if case else (1,E)
    H=(D+B-G)/2
    U=D-2*c*(D+r*H)
    V=B-2*c*(H+r*B)
    assert f+l<=3
    W=U**f*V**l
    if f>=2:W+=2*L*comb(f,2)*D*U**(f-2)*V**l
    if l>=2:W+=2*L*comb(l,2)*B*U**f*V**(l-2)
    if f and l:W+=2*L*f*l*H*U**(f-1)*V**(l-1)
    return tuple((tuple(map(int,t)),v)for t,v in W.terms())

def divide(D,case):
    # Terms with the pole cancelled are returned in their original angle basis.
    a,g,e,f,l=D
    t=l if not case else g
    for i in range(t+1):
        for j in range(f+1):
            if not (i or j):continue
            z=comb(t,i)*comb(f,j)*(-1)**(i+j+1)
            q=i+j-1
            yield (a,t-i if case else q,e,f-j,q if case else t-i),z

def records(idx,color,case):
    from v20endFAsplit import split60
    if idx==60:T=split60(color)[1]
    elif idx==600:T=split60(color)[2]
    else:T=groups()[idx][-1]
    return [row for row in T if row[0]==color and row[3][1+3*case]==-1]

def canceled(idx,color):
    if idx==600:
        from v20endFAsplit import split60
        for row in split60(color)[2]:
            D=row[3]
            if min(D[1],D[4])>=0:yield row
    for case in (0,1):
        for c,j,X,D,num,den in records(idx,color,case):
            for ex,z in divide(D,case):yield c,j,X,ex,num*z,den

def raw(idx,color,case,allow_s=False):
    I,J,T=groups()[63 if idx==600 else idx]
    if 7 in J:raise ValueError('The harmonic external denominator is J13, not J7')
    k=I.count(15)
    out=defaultdict(zero0)
    swap,orient=divmod(case,2)
    for c,j,X,D,num,den in records(idx,color,orient):
        a,g,e,f,l=D
        if (e<0)!=bool(swap):continue
        M=X[2]+1 if orient else X[0]+2
        N=X[1]+2
        O=X[3]+1
        L0=l if not orient else g
        for (i,z,r0,h0,L),w in contract(orient,L0,f):
            n=k+2-L
            g0=Q(num,den)*b**j*w*rf(1-b,n-1)
            # Monomial in original attached x, R, S, r, X=x+p, s'=S-p,
            # g+S, g+p, z=theta X r/W, and the two external denominators.
            xx=M-1
            rr=N-k-2
            ss=O-2*L-h0
            r=r0+k+1-(n-1)
            x=1-n
            sp=L-1+h0
            G=-k+L
            H=k-2*L-h0
            tau=n-2
            # Jacobian including d beta=R/r^2 dr is X P^2 B/(t U^2).
            if (ss<0)!=allow_s:continue
            for (state,X0,P0,A0,Q0,V0,M0),coeff in angular(case,-a-i,e+z,n).items():
                for j0 in range(ss+1) if ss>=0 else (0,):
                    # S = X a h/U + P s
                    o=ss-j0 if ss>=0 else 0
                    key=(1+xx+x+X0+j0,2+rr+r+sp+G+H-5-len(J)+P0+o,
                         rr+r+P0,j0,A0,0,1+rr+r,-1+r+tau,-tau+j0,
                         sp+o,-2-xx-j0,-r-G-H,H,G,-5,-len(J),Q0,V0,M0)
                    out[state,key]+=g0*coeff*(comb(ss,j0)if ss>=0 else 1)
    return clean(out)
if __name__=='__main__':
    for case in (0,1):
        for idx in (60,62,63,600):
            for pole in (False,True):
                R=raw(idx,4,case,pole)
                if not R:continue
                print(case,idx,pole,len(R),min(v.prec for v in R.values()),flush=True)
                print([(min(x),max(x))for x in zip(*(K for i,K in R))])
