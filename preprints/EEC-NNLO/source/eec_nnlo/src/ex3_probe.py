"""Exploratory denominator printout. No table or solver imports this module."""
from exch_reduce import fields,x
import sympy as s,time
g,A,B,m=s.symbols('g A B m')
E,H,Z,F=fields(g,A,B,m)
for i,row in enumerate(F):
 print(i)
 for k,f in enumerate(row):
  print(k,len(str(f)),s.factor(s.denom(f)))
  if k==2: f=f.subs(x,1-x)
  if k in [1,2]:
   num,den=s.fraction(s.cancel(E*f))
   W=s.rem(num*s.invert(den,E,x),E,x) if len(str(f))>1200 else 0
   v=s.cancel(f-W/E)
   print('W',s.factor(W))
   print('V',len(str(v)),s.factor(s.denom(v)))
   if len(str(v))>1000 and W==0: continue
   f=v
  print(s.apart(f,x))
