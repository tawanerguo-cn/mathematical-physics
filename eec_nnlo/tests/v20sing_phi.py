"""Independent azimuthal projection versus rational and root moments."""
from v20sing_cross import *
import numpy as np
import singlet_born as b
from scipy.special import spence
from scipy.integrate import quad
from v20four_k import unpack
def vv(h):
 def p(x):return sum((int(c.p)/int(c.q))*.7**int(i)*.4**int(j)*.5**int(q) for (i,j,q,*_),c in x.terms())
 return p(h.num)/p(h.den)
P=rational_parts()
M=measures(P)
A,B,Y,g,m,J,Z,t=map(vv,[A,B,Y,g,m,J,Z,t])
x=A+g;y=B+g
L=np.log(A/m);L2=np.log(B/m)
alp=vv(a);q=vv(q);lam=1-Z
C0=L*L2+(L+L2)*np.log(Z)-spence(Z)
for u in [.1,.3,.5,.8,.95]:
 v0=u+Z-2*u*Z;w=2*np.sqrt(u*(1-u)*Z*(1-Z))
 def f(phi):
  V=v0+w*np.cos(phi)
  return b.Gs(A*u,g,A*(1-u),B*V,m,B*(1-V))*J/4
 f0=quad(f,0,np.pi,epsabs=1e-12)[0]/np.pi
 def mass(u):
  vs=u+Z-2*u*Z
  return np.sqrt((g+A*u+B*vs)**2-(B*w)**2)
 terms={}
 for p,(pol,poles) in P.items():
  term=sum(vv(c)*u**j for j,c in enumerate(pol))+sum(vv(c)/(u-{'o':0.,'a':x/A,'b':-y/A}[j])for j,c in poles.items())
  terms[p]=term
 qq,ss,hh,kk=terms.values()
 total=qq+ss*np.sign(u-lam)+hh/mass(u)+kk/mass(1-u)
 assert abs(f0-total)<1.e-11
 def rr(p,u):
  if p==1:v=u/lam
  elif p in (2,3):
   l=u if p==2 else 1-u
   v=max(np.roots([1-alp,alp-l*(1-q),-l*q]))
  else:v=u
  t1=sum(vv(c)*(v**h if pole is None else 1/(v-vv(vl[pole]))**h)for (pole,h),c in M[p].items())
  jac=1 if p==0 else lam if p==1 else mass(u if p==2 else 1-u)/(t*(q+(1-q)*v))
  return t1/jac
 np.testing.assert_allclose([rr(i,u) for i in range(4)],[qq+ss,-2*ss,hh/mass(u),kk/mass(1-u)],rtol=0,atol=1e-11)

S0=vv(M[1][0,1]);H0=vv(M[2][0,1]);K0=-vv(M[3][1,1])
print('constants',C0,lam,alp,q,S0,H0,K0)
print('boundaries',[C0*c*np.log(w)for w,c in [(lam,S0),(alp/q,H0),(1+q-alp,K0)]])

