"""Transfer 23 to leg 3, retaining a 13 angular pole and S5 or S14."""
from collections import defaultdict
from functools import lru_cache
from math import comb,factorial
from v20rfthirteen_chain import factors,weight,evaluate
from v20rfthirteen_mv import clean,zero,sy,valdict,single
from v20rfthirteen_tri import b,beam,h,one
from v20rfbeam_core import angular as kernel
from v20rfthirteen import degree

@lru_cache(None)
def powers(k,m,l):
    """b int U^(k+2b)(1-U)^m/(A-vrU)^l, in A,vr,A-vr and the extra period."""
    assert k>=-1 and l in (0,1,2)
    T=defaultdict(zero)
    if not l:
        V=one/2/beam.rising(1+2*b,m)if k==-1 else b/beam.rising(k+1+2*b,m+1)
        T[0,0,0,0]=V*factorial(m)
    else:
        for u in range(m+1):
            c=comb(m,u)*(-1)**u
            if l==2:T[0,-1,0,-1]+=b*c
            for j,a,r,v in weight(k+u):
                w=v*c*(-1 if r%2 else 1)
                if l==1:T[j,a,r,0]+=w
                else:T[j,a-1,r,0]-=w*(k+u+2*b)
    return tuple(clean(T).items())

def projections(key,data):
    I,p,J=key
    assert p==(3,4) and set(J)in ({5},{14})
    t=J.count(5)
    T=defaultdict(zero);R=defaultdict(list)
    for c,G in data.items():
        for k,X,D,w,idx in G:
            i,d,j,f,edge=D
            assert edge==f==-1 and min(i,j,d)>=0
            x,y,r,s=X
            H=5-degree(I,J,X)
            g=r+1-i-j
            assert g>=-1
            for a in range(i+1):
                for z in range(j+1):
                    if not a+z:continue
                    coef=(-1)**(a+z+1)*comb(i,a)*comb(j,z)
                    R[c].append((k,X,(i-a,d,j-z,f,a+z-1),w*coef,idx))
            # C=1-v+vr(1-U), S5=C+vx. Partial fractions only for g=-1.
            if g==-1:
                branches=[('d',1,t,1)]+[('w',j0,t+1-j0,-1)for j0 in range(1,t+1)]
            else:branches=[('w'if t else 'd',t,0,1)]
            for l,u,V in factors(i,j):
                assert l<len(I)
                pref=w*b**k*beam.rising(1-b,len(I)-l-1)/h
                for q in range(max(g,0)+1):
                    m=u+q
                    for kind,power,shift,sgn in branches:
                        tag=(c,3+y-len(I),7+x+y+s-len(I)+m-shift,r-l-m+int(g==-1),H)
                        for (dx,dy,ds,dd,de,dk),z in V.items():
                            T[kind,tag,x+2+dx-shift,y+2+dy,s+2+m+ds,dd+d,de+f,len(I)-l-dk,s+1,m,power]+=z*pref*comb(max(g,0),q)*sgn
    Y={kind:[defaultdict(zero),defaultdict(zero)]for kind in ('d','w')}
    for (kind,(c,mm,v,rho,H),x,y,r,d,e,k,s,m,power),w in clean(T).items():
        for (ell,vec),z in kernel(d,e,k):
            for (j,a,vr,end),u in powers(s,m,power):
                E=(x+vec[0],y+vec[1],r+vr+vec[2],*vec[3:])
                if kind=='d':
                    assert end==0
                    tag=(c,mm,v+vr,rho,0,a,H)
                else:tag=(c,mm,v+vr,rho,a,end,H)
                Y[kind][j][tag,ell,E]+=w*z*u
    for index,w in single((I,(3,),J),R).items():
        Y['w'if t else 'd'][0][index]+=w
    return {k:tuple(map(clean,v))for k,v in Y.items()}

def solve(key,data,show=True):
    I,p,J=key
    T=projections(key,data)
    total=defaultdict(int)
    for kind,V in T.items():
        ch=14 if 14 in J else 0
        fixed=()if ch else ((5,)if kind=='w'else (12,))
        A=evaluate((I,(3,),J),V,show,ch,fixed,(0,2),kind)
        for j,w in A.items():total[int(j)]+=sy.sympify(w)
    return valdict({j:sy.expand(v)for j,v in total.items()})
