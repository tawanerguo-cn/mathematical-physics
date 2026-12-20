"""Loop regions of the three ordered rapidity gaps in the four-parton cut."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_uv import *
from flint import fmpz_mat
from functools import cache
import itertools
def chord(M):
    return tuple((i,j,M[i]^M[j],deg(*ends(M[i]^M[j])))for i,j in combinations(range(len(M)),2)
                 if (M[i]^M[j]).bit_count()>=2)
def rank(rows):
    return int(fmpz_mat([list(t)for t in rows]).rank())
def eps(n,j):
    return tuple(int(k==j)for k in range(n))
@cache
def vertices(M,l):
    n=len(M);C=chord(M)
    out=[]
    for U in itertools.product(range(3),repeat=n):
        if min(U):continue
        if any(U[i]+U[j]+2*d[l]<2 for i,j,f,d in C):continue
        A=[eps(n,j)for j in range(n)if U[j]==0]
        B=[plus(eps(n,i),eps(n,j))for i,j,f,d in C if U[i]+U[j]+2*d[l]==2]
        if rank(A+B)==n:out.append(U)
    return out
@cache
def joint(M):
    n=len(M);C=chord(M)
    out=[]
    for V in itertools.product(*(vertices(M,k)for k in range(3))):
        U=tuple(zip(*V));P0=tuple(i for i,e in enumerate(U)if not any(e))
        F0=tuple((i,j,f)for i,j,f,d in C if plus(U[i],U[j],scaled(d,2))==(2,2,2))
        if not P0 or not F0:continue
        A=[eps(n,j)for j in P0]+[plus(eps(n,i),eps(n,j))for i,j,f in F0]
        if rank([(*v,int(sum(v)>1))for v in A])<n+1:continue
        out.append((U,P0,F0))
    return out
@cache
def permM(M):
    out=[]
    for perm in L:
        a,f=shift([],perm)
        o=(0,3,*(perm.index(i)+1 for i in (2,3)))
        H=tuple(sum(1<<o[j]for j in range(4)if m>>j&1)for m in M)
        out.append(H)
    return tuple(out)
def bymask(e,M):
    for ii,H in enumerate(permM(M)):
        a,ext=shift(e,L[ii])
        E0=tuple(map(int,np.array([deg(*ends(u))for u in ext]).sum(0)))if ext else (0,0,0)
        N=len(H)
        U0=((0,0,0),)*N;T=[]
        F=tuple((i,j,f)for i,j,f,d in chord(H)if not any(d))
        if F:T.append((2,U0,tuple(range(N)),F,E0))
        for V,S,B in joint(H):
            U=tuple(tuple(t//2 for t in v)for v in V)
            D=diff(plus(E0,(N-2,)*3),plus(*U))
            T.append((3,U,S,B,D))
        for sl,U,S,B,D in T:
            if min(D)>=1:yield a,ext,H,sl,U,S,B,D

def select():
    import v20kernel as ker
    from v20input import save_lines
    from itertools import islice
    t0=time.monotonic()
    cnt=Counter();tab=Counter()
    def records():
        for i,(e,M,R) in enumerate(getlines('RV')):
            plan=list(bymask(e,tuple(M)))
            if not plan:continue
            f=ker.family('RV',i)
            for col in sorted(set(a[-1]for a in f.rows)):
                T=(v for v in f.loop_terms(col)if v[1]<=2)
                while True:
                    X=list(islice(T,6000))
                    if not X:break
                    cnt['raw']+=len(X)
                    m0=np.array([row[2]for row in X],dtype=np.int16)
                    x0=np.array([row[3]for row in X],dtype=np.int16)
                    l0=np.array([row[4]for row in X],dtype=np.int16)
                    lap=(l0-x0.sum(1))//2
                    for j,(a,ext,H,sl,U,S,B,D) in enumerate(plan):
                        R0=m0[:,a]
                        r=np.array(D)-1-R0@DD-x0@np.array(U)-(sl-2)*lap[:,None]
                        idx=np.flatnonzero((r>=0).all(axis=1))
                        if not len(idx):continue
                        cnt[sl]+=len(idx)
                        Y=[]
                        for k in idx:
                            d=tuple(map(int,r[k]));tab[sl,d]+=1
                            Y.append([d,int(lap[k]),list(map(int,R0[k])),X[k][3],X[k][1],str(X[k][5])])
                        yield [i,j,col,Y]
            if i%25==0:print(i,round(time.monotonic()-t0),dict(cnt),flush=True)
    save_lines(results/'v20backrad_rvsel.jsonl.gz',records())
    print('full',cnt,tab)
if __name__=='__main__':select()

