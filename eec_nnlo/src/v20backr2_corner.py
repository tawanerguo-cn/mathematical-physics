"""Intersections of the m=2 rapidity divisors, including all powers of log y."""
from v20rfguard import guard
if __name__=='__main__':guard(865)
from v20backr2_gamma import *
from math import prod
@cache
def expU(n,k):
    return prod(n-j for j in range(k))//factorial(k)

def radial_ct(i,j,R,U,A,C):
    # r^R (1+r)^U (Y+rX)^A [(1+r)(Y+rX)-r]^C.
    if R>0:return {}
    vals=Counter()
    for d in range(-R+1):
        for a0 in range(-R-d+1):
            for q in range((-R-d-a0)//2+1):
                m=-R-d-a0-2*q
                f=expU(U,d)*expU(A,a0)*expU(C,q+m)*comb(q+m,q)
                if f:
                    for (x,y),w in polyXY(m,0,0).items():
                        vals[i+a0+q+x,j+A-a0+C-q-m+y]+=f*w*((-1)**m)
    return {k:v for k,v in vals.items()if v}

@cache
def ct(i,j,R,U,A,C,e):
    if e==1:return radial_ct(i,j,R,U,A,C)
    return {(k,l):q for(l,k),q in radial_ct(j,i,-R-U-A-2*C,U,A,C).items()}

@cache
def central_rows(k):
    return list(readface(1,k))

def face_weight(w0,w1,w2,h):
    return (w0,b*h*w1,b**2*h**2*w2)
def corners():
    out=defaultdict(pp)
    for k in (1,2):
        T=defaultdict(lambda:[zero0,zero0,zero0])
        for (col,sh,L,X,Y,R,U,A,C,(s,t)),w in central_rows(k):
            g=loop0(sh,L)*norm()
            for e in (-1,1):
                for (i,j),q in ct(X,Y,R,U,A,C,e).items():
                    Z=T[col,i,j,e,s]
                    for l,v in enumerate(w):
                        if v:Z[l]+=cut(g*q*v)
        for (col,i,j,e,s),w in T.items():
            def coef(x,y):
                return multiply(transverse(i,j,x,y),face_weight(*w,x+y))
            q11,q10,q01,qm=coef(1,1),coef(1,0),coef(0,1),coef(1,-1)
            out[col,k,0]+=cut((q11[2]-q10[2]-q01[2]+e*(s*qm[2]-q10[2]+q01[2]))/2)
            out[col,k,1]+=cut(b*(q11[1]-e*qm[1])/2)
            out[col,k,2]+=cut(b**2*q11[0]/2)
    return out

def full_edges():
    out=defaultdict(pp)
    for u in (0,2):
        for k in (1,2):
            for (col,sh,L,X,Y,R,U,A,C,s),p in readface(u,k):
                assert not(A or C or s)
                q=multiply(external(sh,L,R,U),transverse(X,Y,int(u==2),int(u==0)))
                out[col,k,0]-=cut((q[1]*p[0]+q[0]*p[1]*b)*norm())
                out[col,k,1]-=cut(q[0]*p[0]*b*norm())
    return out

def compress():
    # Coefficients of the radial finite part with insertions 1, log r, log X, log Y.
    out=defaultdict(pp)
    for k in (1,2):
        for (col,sh,L,X,Y,R,U,A,C,(s,t)),w in central_rows(k):
            g=loop0(sh,L)*norm()
            key=(col,k,X,Y,R,U,A,C)
            out[key+('one',)]-=cut(g*w[1]*b)
            out[key+('base',)]-=cut(g*w[0]*b)
            if s!=t:out[key+('r',)]+=cut(g*w[0]*Q(s-t,2))
            out[key+('Y'if s==1 else'X',)]-=cut(g*w[0])
    return {k:v for k,v in out.items()if v}

def extract():
    groups=[]
    for p in POINTS:
        setz(*p)
        groups.append(compress())
    keys=sorted(set().union(*groups))
    print(len(keys),Counter(k[-1]for k in keys))
    rows=[]
    for key in keys:
        w=[str(restore([T.get(key,zero0)[j]for T in groups]))for j in range(CAP)]
        if any(k!='0'for k in w):rows.append([key,w])
    save_lines(results/'v20backr2_center.jsonl.gz',rows)
    print('center records',len(rows))
if __name__=='__main__':
    t=time.monotonic()
    for f,name in ((corners,'corners'),(full_edges,'edges')):
        val=reconstruct(f,name)
        print(name,len(val),round(time.monotonic()-t,1),flush=True)
    extract()
