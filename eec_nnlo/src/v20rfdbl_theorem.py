"""All-N five-denominator reduction before expanding the angular inverse series."""
from v20rfdbl_top import *
from v20rfour import base_rows
from math import comb
from itertools import product
def cuts():
    T=defaultdict(lambda:defaultdict(Q))
    overview=[]
    for j,I,J,P in base_rows():
        if I not in GROUPS:continue
        assert set(J)<={7,11}
        poles=Counter(tuple(i for i,m in enumerate(d)if m<0)for c,a,X,d,p,q in P)
        overview.append((j,I,J,len(P),list(poles.items())))
        for c,a,X,D,p,q in P:
            assert min(D)>=-1 and D[4]>=0 and degree(I,J,X)==j-3
            k=I.count(15)
            if not k or sum(m<0 for m in D)<2:continue
            m,n,e,f,w=D
            assert m>=0 and e==-1 and min(n,f)==-1 and max(n,f)>=0
            same=f<0
            l=max(n,f)
            num=Q(p,q)*((-1)**(m+l))
            x,y,r,s=X
            for u in range(min(w,k-1)+1):
                h=x+w-u+(0 if same else l),y+w-u+m+(l if same else 0),r-w-m,s-w-l
                h0,h1,h2,h3=h
                swap=(h0,h1,h3,h2)if same else(h1,h0,h3,h2)
                for Y,S in [(h,J),(swap,tuple(18-m for m in J))]:
                    T[j,k-u,same,c][*Y,-S.count(7),-S.count(11),j-3,a]+=num*comb(w,u)/2
    return {k:{m:z for m,z in L.items()if z}for k,L in T.items()},overview

def prove():
    C,info=cuts()
    out=[]
    assert {(same,c)for (j,k,same,c)in C if j==3 and k==1}==set(product([False,True],range(3)))
    for (j,k,same,c),V in sorted(C.items()):
        A,B=expression(V)
        if j==3 and k==1:
            z=x*x*(1+b)*(b**3-3*b**2+4*b+4)*(Q(1),Q(-3,2),Q(1,2))[c] if same else x*y*(1+b)**3*(1,-2,1)[c]
            assert A*r*s==B*T*z
        else:assert not A
        out.append([j,k,same,c,str(A),str(B)])
        print(j,k,same,c,A.factor()if A else 0,B.factor(),flush=True)
    save(1,'allN_cut',dict(groups=info,cuts=out))

if __name__=='__main__':prove()

