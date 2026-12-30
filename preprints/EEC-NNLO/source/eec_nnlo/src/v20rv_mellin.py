"""Mellin projection of homogeneous internal scalar functions in the 1+3 RV rows."""
from collections import defaultdict, Counter
from math import prod
from itertools import combinations
from v20rv_tri import triangles
from v20rv_table import read,Q
from v20rv_fuchs import C,Mat,Sys,eye,B,half,ctx,blocks,stack
from flint import acb_poly as P

def functions(T,b,sector='tri'):
    if sector in ('all','simple'):
        from v20rv import rows
        ratio=(-b).gamma()*(1+b).gamma()**2*(2+2*b).rgamma()
        for (F,M,N,G,other),D in rows(b,T).items():
            p=[F,M,N]
            S=[j for j,u in enumerate(p) if u[1]==-1]
            for c,v in D.items():
                yield c,other,tuple(u[0]for u in p),S[0]if S else 0,len(S),0,v/ratio
    if sector=='simple':return
    # (color, which cross, F,M,N, dimensional shift, L) -> coefficient
    terms=triangles(b,T)
    for (color,t,F,M,N,X,L),v in terms.items():
        for i,j in combinations(range(3),2):
            k=3-i-j
            if t==j:i,j=j,i
            order=(2-k,2-j,2-i)
            yield color,t==k,tuple([F,M,N][h] for h in order),order.index(0),X,L,v

# gamma corrections: shift of base t+s, with t=constant + b*coefficient.
def scale(Z,c,a,n,sign=1):
    for j in range(min(n,0),max(0,n)):
        Z[c+j,a]+=sign if n>=0 else -sign

# kind in 0,1,2 (detector, spectator value, spectator derivative).
def terms(T,b,sector='tri'):
    for color,third,p,z,X,L,v in functions(T,b,sector):
        F,M,N=p
        # z=0: exceptional mass measured, z=1/2: endpoint with third.
        x,y=(X,0)if z==0 else(0,X)
        if not third:
            ins=[(0,1,-1,-1,1,()),(0,1,-1,0,-1,())]
        else:
            ins=[(1,0,0,0,1,()),(2,0,0,0,1,((-1,-3),(-1,-3))),
                 (2,0,1,0,-1,((-1,-3),(0,0))),(2,0,0,1,-1,((-1,-3),(0,0))),
                 (2,0,1,1,1,((0,0),(1,0)))]
        for kind,i,j,l,sg,fac in ins:
            shifts=[4-F+i,-1-M+j,-1-N+l]
            slopes=[5,-3,-3]
            slopes[z]+=X
            Z=Counter(fac)
            g=sum(shifts)-L
            scale(Z,-1,-3,j-M)
            scale(Z,-1,-3,l-N)
            if y:
                n=j-M if z==1 else l-N
                scale(Z,-1,-3,n,-1)
                scale(Z,-1,-3+y,n)
            scale(Z,-1,-3,kind-1 if kind!=1 else 0,-1)
            scale(Z,0,-1+x+y,g,-1)
            weight=v*sg
            if z==0:
                for a in range(1,L+1):
                    Z[Q(shifts[1]+shifts[2]-a,2),-3]-=1
                    weight/=2
            else:
                rem=3-z
                for a in range(1,L+1):
                    weight/=shifts[0]+shifts[rem]-a+b*(slopes[0]+slopes[rem])
            yield (kind,x,y),color,shifts[0],Z,weight

def grouped(T,b,sector='tri'):
    fam=defaultdict(list)
    for key,c,t,Z,w in terms(T,b,sector):fam[key].append((c,t,Z,w))
    for (kind,x,y),tt in fam.items():
        D=min(t for c,t,Z,w in tt)
        poles=Counter()
        for c,t,Z,w in tt:poles|=-Z
        deg=max(sum(Z.values())+t-D+sum(poles.values())for c,t,Z,w in tt)
        yield (kind,x,y),tt,D,poles,deg

if __name__=='__main__':
    T=read()
    for k,tt,d,p,deg in grouped(T,Q(1,13)):
        print(k,len(tt),d,sum(p.values()),deg,p)

