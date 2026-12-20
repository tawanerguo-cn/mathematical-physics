"""Compare the projected PS angular kernel with direct orientation sampling."""
from v20na_rings import *
from v20na_ps import joined,parts,base,fmpq
from v20na_psang import line
from math import prod
def ident(Y):
 k,l,g,i,a,b,h,y,c,f=Y
 inp=[i-k,(a+c)/2,(a-c)/2,k,(b-l+f-g)/2,(b-l-f+g)/2,y,h,(l+g)/2,(l-g)/2]
 p=base.direct([fmpq(int(2*val),2)for val in inp])
 A,rc,L=joined(); w=A[0](*Y)/A[1](*Y)
 total=0
 for r in [0,1,2]:
  if r==2:Y=[k,l,-g,i,a,b,h,y,-c,-f]
  val=0
  for (mode,j,id,n),(P,D0)in parts().items():
   if mode!=int(r>0):continue
   Z0=P(*Y)/D0(*Y)
   ss=([0]if j==1 else [5]*max(0,j-1))+[id]*n+[6]*mode
   val+=Z0/prod(line[t](*Y)for t in ss)
  assert val==(rc[0](*Y)/rc[1](*Y)/(Y[1]+Y[2])if r else w)
  total+=val
 assert total==p
 return True
def node(z,q,h,t,l,cp):
 S,I,J,s,l,Y,Z,p,r,w=fields(z,q,h,t,l)
 y=Y+Z*cp
 return ((1-l)*S,(1-l)*I,J+l*I,s,S*l,(1-l)*(p*y-I),(r+l*p)*y-2*s-J-l*I)

def raw(X,A,B,s,v,C,F,n=60):
 m=np.array([[0,A*v/2,C*v/2],[A*v/2,s*v,0],[C*v/2,0,-s*v]])
 O=np.array([X,B,F])/2
 H=np.linalg.cholesky(O[:,None]*O[None,:]-m)
 y,w=np.polynomial.legendre.leggauss(n)
 c=np.pi*(np.arange(2*n)+.5)/n
 r=np.sqrt(1-y[:,None]**2)
 arr=np.broadcast_arrays(y[:,None],r*np.cos(c),r*np.sin(c))
 x,t,G=(O[:,None]+H@np.array(arr).reshape(3,-1))
 Y=[x,t,G,X,A,B,s,v,C,F]
 def ev(P):
    return sum(float(a)*prod(z**int(p)for z,p in zip(Y,q)if p)for q,a in P.terms())
 val=0
 for (mode,j,id,n0),(P,D0)in parts().items():
    ss=([0]if j==1 else [5]*max(0,j-1))+[id]*n0+[6]*mode
    def fun():return ev(P)/ev(D0)/prod(ev(line[k])for k in ss)
    val+=fun()
    if mode:
        for i in (2,8,9):Y[i]*=-1
        val+=fun()
        for i in (2,8,9):Y[i]*=-1
 return np.sum(w[:,None]*val.reshape(n,2*n))/(4*n)
if __name__=='__main__':
 ident([1,4,2,7,3,10,5,6,2,3])
 for l in [.3,.07]:
    p=node(.5,.4,.3,.5,l,.4)
    print('values',p,sphere(*p),raw(*p,n=52),flush=True)
