from v20cycle_probe import *
def polynew(j=5):
    x,y,r,s,u,v,t,a,d=ring().gens()[:9]
    # x=D, s=v
    X=1+x;A=1+a;B=1+d;R=1+r;T=1+t;S=1+s
    G=B*S+x*s;L=B+x;P=G+A*B*x
    E=B+x+u*d;K=T+a*R;J=x*s*a*a*R+a*x*(s+A)+T*A*X*S
    return [A,B,T,S,G,L,P,E,K,1+u]+([J]if j==5 else [X]if j==13 else [])
if __name__=='__main__':
 for u in [0,13,5]:
  F=polynew(u);V=paths0(F)
  print(u,len(V),V[:3])
  if not V:
   for i in range(4,10):
    A=paths0(F[:i]+F[i+1:])
    if A:print('drop',i,str(F[i]),A[:1])
