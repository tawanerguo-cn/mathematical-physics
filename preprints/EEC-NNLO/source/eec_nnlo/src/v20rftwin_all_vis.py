"""Third-root exclusion at arbitrary N and through b^0 for crossed masses.

The finite test uses only the initial angular connection, the t=1 column
and exponent bounds. It never reads the reduced rows of an example N.
See derivations/v20rftwin_all.md for the filtration and regularization.
"""
from v20rfseven_guard import install
if __name__=='__main__': install(800)
import itertools
import json
from math import prod,gcd
from pathlib import Path
import numpy as np
import sympy as s
from scipy.sparse import csr_matrix
from v20jettwin_107project import csr,connection,boundary_vectors
from v20jettwin_107exact import top,periods
from v20rfglobal_twin import load_matrices
from v20rfour import results
assert (results/'v20jettwin_107_matrices.json').is_file()
M=[csr(k)for k in connection()[2]]
V=boundary_vectors()
C=top(periods(3),3)

def norm(A):
 return int(abs(A).sum(1).max()) if A.shape[0] else 0
limit=2**63-1
def active(Z):
 L=Z.reshape(6,7,21,-1);return np.concatenate([L[:2].reshape(14,21,-1),L[3:5].reshape(14,21,-1),(L[2,0]-L[2,2])[None],(L[5,5]-L[5,6])[None]])

def words(A,k,condition):
 for seq in itertools.product(range(4),repeat=k):
  if condition and 3 not in seq:continue
  Z=A
  for j in seq:Z=M[j]@Z
  yield seq,Z

X0=[np.array(v.tolist(),np.int64)for v in load_matrices()][:7]
H0=[]
for q in connection()[1]:
 H0.append(csr_matrix(([x for r in q.values()for x in r.values()],([i for i,r in q.items()for j in r],[j for r in q.values()for j in r])),shape=(147,147)))
def primitive(x):
 y=np.gcd.reduce(x)
 if not y:return None
 v=x//y
 if v[np.flatnonzero(v)[0]]<0:v=-v
 return tuple(v)

def topcols(n):
 v={}
 for key,l in C.items():
  for a in s.Add.make_args(l[n]):
   r,m=a.as_coeff_Mul()
   if r:v.setdefault(str(m),{})[key]=r
 for mon,d in v.items():
  D=int(s.ilcm(1,*(int(v.q)for v in d.values())))
  assert sum(abs(int(D*a))*9 for a in d.values())<limit
  yield mon,sum((int(D*a)*V[k]for k,a in d.items()),np.zeros(882,np.int64))[:,None]

# h=1/H. The h=0 residue is the old H=infinity residue.
H0[0]=-sum(H0)
assert 4*max(int(abs(A).sum(0).max())for A in [*H0,*X0])**4<limit
assert norm(M[0])+7<500
# Check the actual exponents of the two-beam family.
meta=json.loads((results/'v20rftwin_support.json').read_text('utf8'))
src=[a for a in meta['groups']if len(set(a['J']))==2]
assert all(a['J']==[13,14] and a['k']==0 and
           min(a['minimum'][5:7])>=-1 for a in src)

def signed(s,j,k,r):
 v=np.zeros(147,np.int64)
 if j>=0:v[j*21:j*21+21]+=r
 if k>=0:v[k*21:k*21+21]-=r
 w=primitive(v)
 if w is not None:s.add(w)
def xspace():
 """R all rows, O rows allowed at h=0, B at h=1-t/(1+t)^2.
 A finite raised pole k can create a simple pair (j,k) but never
 another raised pole at j. The polynomial part uses k=-1.
 """
 e=np.eye(21,dtype=np.int64)
 R=[set()for _ in range(5)];B=[set()for _ in range(5)];O=[set()for _ in range(5)]
 for i in range(18,21):
  for k in ((1,3,4,5,6,-1) if i==18 else (1,3,4,-1)):
   if k>=0:signed(R[0],k,-1,e[i])
   def rec(p,d,flag):
    if d==4:return
    for j,Mx in enumerate(X0):
     g=p@Mx
     if not g.any():continue
     a=flag or {j,k}=={5,6}
     if k!=j:
      signed(R[d+1],j,k,g)
      if a:signed(B[d+1],j,k,g)
      if (k==1 and j==0)or(k<0 and j==2): signed(O[d+1],j,k,g)
      if d>=2:signed(O[d+1],j,k,g)
     rec(g,d+1,a)
   rec(e[i],0,False)
 for S in (R,O,B):
  for d in range(1,5):S[d]|=S[d-1]
 return R,O,B
R,O,B=xspace()
print('X',[[len(v)for v in S]for S in (R,O,B)])
def yspace():
 """Track up to three b factors for the projected rows, four for
 rational denominators involving a non-Euler root.
 """
 Y=[set()for d in range(5)]
 bad=[set()for d in range(5)]
 def put(A,j,k,P):
  v=np.zeros((6,147),np.int64)
  if j>0:v[j]+=P
  if k>0:v[k]-=P
  if j<0:v[0]+=P
  if k<0:v[0]-=P
  q=primitive(v.reshape(-1))
  if q is not None:A.add(tuple((i,int(q[i]))for i in np.flatnonzero(v.reshape(-1))))
 for d in range(4):
  for source,idx in [(R[d],(-1,1,3,4)),(O[d],(0,)),(B[d],(5,))]:
   def rec(C,n,flag):
    if n==4 or (n==3 and k not in (0,1,5) and not flag):return
    for j,Mh in enumerate(H0):
     G=C@Mh
     if not G.any():continue
     a=flag or (k,j)in ((1,2),(0,5),(5,0),(5,2))
     if k!=j:
      if n<3:put(Y[n+1],j,k,G)
      if a:put(bad[n+1],j,k,G)
     rec(G,n+1,a)
   for v in source:
    for k in idx:
     if k>=0:put(Y[d],k,-1,np.array(v))
     rec(np.array(v),d,False)
 return Y,bad

Y,bad=yspace()
print('Y',[[len(v)for v in S]for S in (Y,bad)],flush=True)
def SM(Tab):
 a=[];b=[];c=[]
 for r,L in enumerate(sorted(Tab)):
  for j,v in L:a.append(r);b.append(j);c.append(v)
 return csr_matrix((c,(a,b)),shape=(len(Tab),882),dtype=np.int64)

def correction(Z):
 """Representative of the two marked-point differences on ker(sum M_i Y_i)."""
 assert not (Z%denM).any()
 out=Z.copy().reshape(6,7,21,-1)
 for k,i,j in ((2,0,2),(5,5,6)):
  D=out[k,i]-out[k,j]
  out[k]=0
  out[k,i]=D
  out[k,3]=-(invM@X0[i]@D)//denM
 return out.reshape(882,-1)
mat=s.Matrix(X0[3].tolist()).inv()
denM=int(s.ilcm(*(int(v.q)for v in mat)))
invM=np.array((mat*denM).tolist(),np.int64)


def terminal():
 # No pole at a third or fourth root can be produced at lower grade.
 assert not any(bad[:3])
 for d in (3,4):
  P=SM(bad[d])
  if not P.shape[0]:continue
  for n in range(5-d):
   Y0=np.hstack([a for _,a in topcols(n)])
   for k in range(5-n-d):
    for seq,v0 in words(Y0,k,False):
     assert norm(P)*denM*int(abs(v0).max())*500<limit
     assert not (P@correction(v0*denM)).any(),(d,n,k,seq)
def krylov():
 """Include the entire t=0 matrix orbit. Each update is a monic
 recurrence up to nonzero column factors, terminated only when the
 projected column vanishes exactly.
 """
 D=[[]for _ in range(4)];mmax=0;kmax=0
 for n in range(4):
  A=np.hstack([Y0 for _,Y0 in topcols(n)])
  assert int(abs(A).max())*max(map(norm,M))**(5-n)<limit
  for k in range(2,6-n):
   for seq,Z in words(A,k,True):
    if not active(Z).any():continue
    for p,a in enumerate([0,2,1,-1,3,-2,4,-3,5,-4,6,-5,7,-6]*6):
     if not active(Z).any():break
     assert int(abs(Z).max())*500<limit
     D[5-n-k].append(Z)
     Z=M[0]@Z-a*Z
     d=np.gcd.reduce(Z,axis=0);d[d==0]=1;Z//=d
     mmax=max(mmax,int(abs(Z).max()))
    else:raise ValueError(seq)
    kmax=max(kmax,p)
 print('max',mmax,kmax,flush=True)
 return D,mmax,kmax
def project_matrix():
 P=correction(np.eye(882,dtype=np.int64)*denM)
 return csr_matrix(P)
def sweep():
 """Certify all remaining dot products with a deterministic integer bound."""
 bounds=[]
 S=[SM(Y[j])for j in range(4)]
 P=project_matrix()
 # Check the quotient and the absence of the fourth-root matrix directly.
 for k,m in enumerate(M):
  assert not active((m@P-m*denM).toarray()).any()
  if k==4:assert not active(m.toarray()).any()
 assert (P@P-P*denM).nnz==0
 for Vv in V.values():
  assert not active(M[3]@Vv[:,None]).any()
 terminal()
 D,mmax,kmax=krylov()
 print('sizes',[sum(v.shape[1] for v in g)for g in D],list(map(norm,S)),norm(P),flush=True)
 moduli=(1000000007,1000000009,998244353,1004535809)
 assert all(gcd(a,b)==1 for a,b in itertools.combinations(moduli,2))
 assert max(map(norm,S+M+[P]))*max(moduli)<limit
 for d,L in enumerate(D):
  Z=np.hstack(L)
  B=int(abs(Z).max())*norm(P)*max(norm(S[d-r])*max(map(norm,M))**r for r in range(d+1))
  assert prod(moduli)>2*B
  for q in moduli:
   def inspect(Z,j,word):
    if not Z.any():return
    R=(S[j]@((P@Z)%q))%q
    if R.any():
     i,l=np.argwhere(R!=0)[0]
     raise ValueError('bad',d,word,l,S[j].getrow(i).indices.tolist())
    if j:
     for k,m in enumerate(M[:4]):inspect((m@Z)%q,j-1,word+(k,))
   for t in range(0,Z.shape[1],120):inspect(Z[:,t:t+120]%q,d,())
  print(d,B,flush=True)
  bounds.append(B)
 out=dict(count=sum(h['count']for h in src),
          X={k:list(map(len,t))for k,t in [('all',R0),('h0',O),('moving',B0)]},
          H=list(map(len,Y[:4])),rational_collision=list(map(len,bad)),
          initial_constants={n:[m for m,a in topcols(n)]for n in range(4)},
          orbit_widths=[sum(v.shape[1]for v in g)for g in D],orbit_max=kmax,
          max_orbit_integer=mmax,moduli=moduli,bounds=bounds,modulus_product=prod(moduli),
          max_weight=5,letters=[0,1,-1],
          scope='All fixed N through b^0. Third and fourth roots absent, no assertion about alternating Euler sums.')
 return out
R0,B0=R,B
if __name__=='__main__':
 out=sweep()
 (results/'v20rftwin_all_vis.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
