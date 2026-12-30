"""Angular derivatives and parameter-endpoint finite parts in the four lower groups."""
from v20rvjet_angular_audit import *
from itertools import product
def components(T,N,order):
    m=sum(w<8 for w in N)
    levels=tuple(range(m+1))
    lo,wl,out=combine(T,N,order,preferred=levels)
    P,B,V,M,cones,slope=chart(N,order)
    C=P[0].context();zero=C.constant(0)
    *u,z=C.gens()
    t=u[2]
    der={}
    for g,f in out.items():
        for j in range(3):
            der[g,j]=f.compose(*u,zero)
            f=f.derivative('z')
    h=Poly([0,1]);ph=Poly([(-1)**i for i in levels])
    for k,(i,j)in enumerate(pairs):
        th=Poly([int(lo[-1]),-3*int(order[0]not in(i,j))])
        a=Poly([int(wl[4])]);b=Poly([int(wl[5]),1])
        parts={(0,0):[th*(th+h),1+h+2*th,Poly([1])],
               (1,0):[a*(1+h+2*th),2*a],(0,1):[b*(1+h+2*th),2*b],
               (1,1):[2*a*b],(2,0):[a*(a-1)],(0,2):[b*(b-1)]}
        for g in levels:
            if g in out and der[g,0]:yield False,k,g,wl,lo,der[g,0]
        for (df,dg),co in parts.items():
            w=wl.copy();w[4]-=df;w[5]-=dg
            mult=t*P[4].derivative('z')**df*P[5].derivative('z')**dg
            if not mult:continue
            for level in levels:
                R=sum((der[m,J]*q for J,g in enumerate(co)for m in out if m<=level and (q:=(ph*g)[level-m])),zero)
                if R:yield True,k,level,w,lo,R*mult
def both(N,T):
    for order in perm:
        P,B,V,M,cones,slope=chart(N,order)
        for flag,k,b,wl,lo,G in components(T,N,order):
            D=list(G.terms())
            i,j=pairs[k]
            terms=np.array([list(map(int,e)) for e,v in D])
            assert not any(terms[:,-1])
            w0=V@(lo[:-1]+B[i]+B[j])+M@wl
            L=terms[:,:-1]@V.T+w0
            S=slope-3*int(order[1]not in(i,j))*V[:,2]
            neg=L<=0
            used=np.flatnonzero(neg.sum(1)>=2+b)
            if not len(used):continue
            D=[D[g]for g in used]
            L=L[used];terms=terms[used];neg=neg[used]
            for q in cones:
                n=neg[:,q].sum(1)+1-b
                sel=np.flatnonzero(n>=3)
                if len(sel):yield flag,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S
def scan2(c):
    for N,T in rows(c).items():
        if N==(0,1,3,7,15):continue
        w=Counter();high=Counter()
        for flag,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S in both(N,T):
            for z in sel:
                f=q[L[z,q]<=0];neg=f[L[z,f]<0]
                if b>=3:high[b]+=1
                if not len(neg)and n[z]<=4 and all(S[f]):continue
                w[flag,int(n[z]),int(b),tuple(int(v)for v in L[z,neg]),bool(any(S[f]==0)),int(np.sum(V[f,2]))]+=1
        print(c,N,w,high,flush=True)
if __name__=='__main__':
    for c in sys.argv[1:]:scan2(c)
