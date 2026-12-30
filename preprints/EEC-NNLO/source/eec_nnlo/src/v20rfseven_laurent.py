"""Positive three-source derivatives in the 12--23 chart at fixed x+y=1."""
from collections import defaultdict
from v20rayform import plus,ring

class Form(dict):
    def __add__(self,q):
        H=Form(self)
        for k,t in q.items():H[k]=H.get(k,0)+t
        return Form((k,v)for k,v in H.items()if v)
    def __neg__(self):return Form((k,-v)for k,v in self.items())
    def __sub__(self,q):return self+(-q)
    def __mul__(self,q):
        H=defaultdict(int)
        for k,t in self.items():
            for g,f in q.items():H[plus(k,g)]+=t*f
        return Form((k,t)for k,t in H.items()if t)

def jet(P):
    K=P.Z
    e=Form({K.one[1]:1})
    def unit(j):
        k=list(K.one[1])
        for h,v in P.ori[j]:k[h]+=v
        return Form({tuple(k):1})
    def chart(*items):
        c,k=K.product(list(items));assert c==1
        return Form({k:1})
    x,y,r,s,u,c,w=map(unit,(0,1,2,3,4,9,11))
    _,z,_,h,d,_,t=ring().gens()[:7]
    B=e+u;m=B+c
    H=1+h;S=1+z;C=1+S*d;X=1+(1+d)*h
    Q=chart((S,1),(X,1))
    A=B+c*y+s+s*w
    G=chart((S,1),(1+d,1),(C,-1))+chart((S,1),(t,1),(X,1),(C,-1),(H,-1))
    # A=D2, G=D3. Use P=(1+u)(1+r)+s and 1+r(1+w)=G.
    V=Q-B*y+c*r
    L=Q+c*(y+r)+s*w
    return {
        (0,): (x*G,G*V-s*y),
        (1,): (x*A,(B*x+s)*L+s*m*w*r),
        (3,): (y*A,(B*y+s)*L+s*r*(B*w-c)),
        (0,1): (x*x,x*V),
        (0,3): (x*y,y*V+s*(G-y-y)),
        (1,3): (Form(),s*A),
        (0,1,3):(Form(),s*x)}

