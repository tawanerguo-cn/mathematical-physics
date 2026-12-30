"""Exploratory resultant scan for the unreduced 7-variable integrand.
The analytic calculation instead starts from the oriented 6-ray form in v20jetdbl_walk.
"""
from v20jetr import *
from collections import Counter
a,l,t,P,p,u,v=ring().gens()[:7]
def compact(cross=0,J=0):
 G=t*u+(1-t)*v
 U=1+a*G
 F=U+p*(a+l)*G
 if cross:F=p*U+(a+l)*(p*p*t*u+(1-t)*v)+a*(a+l)*(1+p)**2*t*(1-t)*u*v
 D=[1+a,a+l,1-l,1-t,1+P,1+p,1-u,1-v,(a+l)*P+l*(1+a),(1+a)*(P+l*(1-t))+(a+l)*t*P*P,U,F]
 if J:D.append(1-l+t*(a+l)*(1+P))
 return getset(D)
def cut(keys,j):
 k=reduce1(keys,j)
 if k is None:return None
 if j not in (1,2,5,6):return k
 return k|getset([f+g for f,g in [split(u,j)for u in keys if deg(u)[j]]])
def walk(keys,ords,path):
 valid=[j for j in ords if all(deg(k)[j]<=1 for k in keys)]
 if not valid or not ords:
  print(path,len(keys),ords)
  return
 for j in valid:
  walk(cut(keys,j),[k for k in ords if k!=j],path+[j])
if __name__=='__main__':
 for cross in [0,1]:
  C=compact(cross,0)
  D=cut(cut(C,5),6)
  if not cross:D=cut(D,4)
  print('cross',cross);print([str(pp(k)) for k in D])
  walk(D,list(range(4+cross)),[])
