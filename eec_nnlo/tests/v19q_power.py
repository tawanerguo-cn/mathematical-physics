from v19qcut import *
for i,(e,d,R,L) in enumerate(readall()):
 if i<240:continue
 for ids,J,M in L:
  if len(ids)!=3:continue
  rest,W,q=dimension(d,R,ids,J)
  for c,(N,D)in M.items():
   U=degrees(N,D,W)
   if min(U)>=0:continue
   print(e,ids,c,min(U),q,flush=True)
   parts=list(regular(d,R,ids,J,c,M))
   X=parts[0][0].context();w=W[np.argmin(U)]
   a=Q(0);b=Q(0)
   for p,F in parts:
    def val(f):return f(*[Q(i+1,i+3)for i in range(len(J)+1)])
    def degree(f):return min(sum(i*j for i,j in zip(r,w))for r in supp(f))
    d=degree(p)-sum(k*degree(f)for f,k in F)
    v=val(initial(p,w))/prod(val(initial(f,w))**k for f,k in F)
    if d==-q:
     a+=v
     b+=v*(val(initial(p,w,q))/val(initial(p,w))-sum(k*val(initial(f,w,q))/val(initial(f,w))for f,k in F))
    elif d==0:b+=v
   print(a,b,flush=True)
   assert not a and not b
   print('PASS',flush=True)
   quit()
