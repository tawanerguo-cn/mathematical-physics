"""Extract the two hard t residues directly from the untruncated CDR tables."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20kernel import *
from v20input import save_lines
from functools import cache
import time,gc,sys
from flint import ctx
ctx.threads=1
rawpath=results/'v20backr1t_raw.jsonl.gz'
def flip(m):
    return (m&3)+2*(m&4)+(m&8)//2
@cache
def base(M):
    n=len(M)
    B=Ctx.get(('X','Y','b')+tuple('u%d'%i for i in range(n)))
    G=B.gens()
    X,Y,b=G[:3];U=G[3:];A=1-X;D=1-Y
    C=Ctx.get(('x','y','a','d','b')+tuple('u%d'%i for i in range(n)))
    H=(X,Y,A,D,b)+U
    S=(A*D,A*Y,0,0,X*D,X*Y)
    S1=(0,-A*Y,A*Y,X*D,-X*D,0)
    E=(3,5,9,6,10,12)
    mm=[m for m in E]
    def trans(S):
        return sum((S[k]*U[i]*U[j] for i,j in combinations(range(n),2)
            for k,m in enumerate(E)if (M[i]^M[j])&m==m),B.constant(0))
    return B,C,H,trans(S),trans(S1)
@cache
def taylor(n,k):
    r=Q(1)
    for j in range(k):r*=Q(n-j,j+1)
    return r
@cache
def expand(c,d,h,k):
    # [t^k] (1-t)^h (1+t(A/D-1))^c (1+t(D/A-1))^d
    # Extra powers of A,D are stored as (A/D)^j.
    out=Counter()
    for i in range(k+1):
        for m in range(k-i+1):
            q=taylor(c,i)*taylor(d,m)*taylor(h,k-i-m)*(-1)**(k-i-m)
            if not q:continue
            for j in range(i+1):
                for l in range(m+1):
                    out[j-l]+=q*comb(i,j)*comb(m,l)*(-1)**(i+m-j-l)
    return tuple((j,w)for j,w in out.items()if w)
def setup(f,sd):
    M=tuple(map(flip,f.M)) if sd else f.M
    ee=Counter(map(flip,f.e)if sd else f.e)
    a,u,v,d,w,z=(ee[j]for j in (3,5,9,6,10,12))
    # X,Y,A,D, 1-t, t, C, D.
    p=(-d-w-z-ee[14],-u-v-z-ee[13],2-a-u-v-ee[7],2-a-d-w-ee[11])
    h=-u-w; k=v+d-1
    return M,p,h,k,-ee[11],-ee[7]
def project(f,col,T):
    sides=[]
    for sd in (0,1):
        M,p,h,k,c,d=setup(f,sd)
        if k<0:continue
        B,C,H,F,R=base(M)
        T['incidences']+=1
        if not F:T['scaleless']+=1;continue
        sides.append((sd,M,p,h,k,c,d,defaultdict(Counter)))
    if not sides:return
    N=len(f.M)
    for _,j,m,U,n,w in f.loop_terms(col):
        L=N-2-(n-sum(U))//2
        T['raw']+=1
        a,r,s,t,o,z=m
        for sd,M,p,h,k,c,d,data in sides:
            i,l,g,q=(s,r,o,t)if sd else(r,s,t,o)
            if l+g>k:continue
            T['support']+=1
            key=(g+q+z,i+l+z,a+i+l,a+g+q,j)+U
            # Store the smooth (1-t) Taylor before summing.
            for v in range(k-l-g+1):
                m1=taylor(i+q,v)
                if m1:data[L,k-l-g-v][key]+=w*m1*(-1)**v
    for sd,M,p,h,k,c,d,data in sides:
        B,C,H,F,R=base(M); X,Y,A,D=H[:4]
        blocks=defaultdict(lambda:B.constant(0))
        for (L,k0),tab in data.items():
            t=C.from_dict({x:w for x,w in tab.items()if w}).compose(*H)
            if not t:continue
            for r in range(k0+1):
                if r and not R:continue
                for j,q in expand(c,d,h,k0-r):
                    # Uniform factor (A D)^(-k) for all blocks.
                    blocks[L+r]+=t*(q*Q((-1)**r,factorial(r)))*R**r*A**(k+j)*D**(k-j)
        basepower=(p[0],p[1],p[2]-k,p[3]-k)
        for L,Z in sorted(blocks.items()):
            if not Z:continue
            T['polys']+=1;T['terms']+=len(Z)
            yield [f.idx,col,sd,M,L,basepower,[[list(map(int,j)),str(w)]for j,w in Z.terms()]]
def iter_raw(path=rawpath):
    with gzip.open(path,'rt',encoding='utf8')as stream:
        for line in stream:
            i,c,sd,M,L,p,t=json.loads(line)
            yield i,c,sd,tuple(M),L,tuple(p),base(tuple(M))[0].from_dict({tuple(j):Q(w)for j,w in t})
def main(ids=None):
    T=Counter();t0=time.monotonic()
    def stream():
        for i,(e,M,rs)in enumerate(routes('RV')):
            if ids is not None and i not in ids:continue
            T['families']+=1
            if not set(e).intersection((5,6,9,10)):continue
            f=family('RV',i)
            for c in sorted(set(t[-1]for t in rs)):yield from project(f,c,T)
            if i%25==0 or ids is not None:
                gc.collect()
                print(i,T,round(time.monotonic()-t0,2),usage(),flush=True)
    path=rawpath if ids is None else results/'v20backr1t_trial.jsonl.gz'
    save_lines(path,stream())
    print(T,round(time.monotonic()-t0,2),usage(),flush=True)
    if ids is None:(results/'v20backr1t_count.json').write_text(json.dumps(T,indent=2),encoding='utf8')
if __name__=='__main__':main(set(map(int,sys.argv[1:]))if sys.argv[1:]else None)
