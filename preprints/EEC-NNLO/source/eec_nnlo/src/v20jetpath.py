from v20connection import *
def search(I,p,ext):
 U,F,T=make(I,p)
 g=ring().gens()
 init=getset([U,F,sum(g[:4])]+[sum(g[i]for i in range(4) if m>>i&1)for m in ext])
 A=set(range(4))|{i for i in range(4,12) if any(deg(a)[i]for a in init)}
 fits=[]
 def rec(K,L,W,R):
  if len(L)==1:
   if next(iter(L))>3:return
   F=[flags(t,R[j+1:]) for j,t in enumerate(W)]
   a=[x for f in F for v in f for i,x in v]
   neg=sum(x<0 for x in a);y=sum(x!=1 for x in a)
   m=prod(map(len,W))
   fits.append((y,neg,m,tuple(R)))
   return
  for i in sorted(L,reverse=True):
   if not any(j<4 for j in L-{i}):continue
   if any(deg(x)[i]>1 for x in K):continue
   u=reduce1(K,i)
   if len(u)>18:continue
   P=[split(x,i)for x in K if deg(x)[i]]
   if prod(map(len,W))*len(P)>5000:continue
   rec(u,L-{i},W+[P],R+[i])
 rec(init,A,[],[])
 return sorted(fits)
