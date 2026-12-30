from v20fraction import *
from v20treecalc import *
def search0(D,mode,last=True):
 A=frozenset(t for t in D if len(t)>1)
 V=[]
 def rec(K,J,l,ord,neg):
  if len(J)==1:
   if J[0]>3:return
   Z=[];b=[]
   for i,P in enumerate(l):
    F=flags(P,ord[i+1:]);Z.append(len(P))
    if any(h!=1 for a in F for m,h in a):b.append((i,F))
   V.append((sum(a[0]<len(l)-1 for a in b),neg,len(b),prod(Z),tuple(Z),ord,b))
   return
  for j in J:
   W=tuple(k for k in J if k!=j)
   if not min(W)<4:continue
   if any(deg(f)[j]>1 for f in K):continue
   P=tuple(split(f,j)for f in K if deg(f)[j])
   if len(P)>5:continue
   non=any(any(c<0 for a,c in f)for f in K if deg(f)[j])
   if last and non and len(J)>2:continue
   U=reduce1(K,j)
   if U is None or len(U)>12:continue
   rec(U,W,l+[P],ord+(j,),neg+int(non))
 rec(A,mode,[],(),0)
 return sorted(V)
if __name__=='__main__':
 ctx.cap=12
 for key in [((13,15),(4,),(12,14)),((13,15),(3,4),(5,))]:
  for label in ('frac','orig','sector0','sector1','scale'):
   print(key,label,flush=True)
   if label in ('orig','scale'):
    I,p,J=key;D=(initial if label=='orig'else scaled)(*key)
   else:
    if label=='sector1' and len(key[1])<2:continue
    T=(FractionChart if label=='frac'else Star)(*key,int(label=='sector1'))
    D,E=T.lean(T.expression())
   V=search0(D,tuple([*range(5),*[7+i for i in key[1]]]))
   print(len(V),V[:2],flush=True)
