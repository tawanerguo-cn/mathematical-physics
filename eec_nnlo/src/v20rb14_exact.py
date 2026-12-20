"""Integral-polynomial parameter shifts for the seven-plus-thirteen family."""
from v20rb14_shift import *
from flint import fmpz_mpoly_ctx as PR
from math import lcm
ring=PR.get(('h','L'))
hh,L=ring.gens()
X=1-L
Z=ring.constant(0)
ONE=ring.constant(1)
@cache
def rise(m,s,n):
    assert n>=0
    out=ONE
    for k in range(n):out=out*(m*hh+s+k)
    return out

def pars(key):
    k,p,n,a,b,d=key
    return 2*hh+1+k,2*hh+1+p,n,hh+a,hh+b,3*hh+d

def theta_mat(P,n,A,S,T):
    u=1-S
    return [[Z,ONE,Z],[Z,Z,ONE],
            [-X*(P*n*u),L*A*(T-1)-X*(P*n+(P+n)*u),L*(A+1-T)-X*(P+n+u)]]

def system_mat(lo,f0):
    K,P,n,A,D,d=pars(lo);T=K+P
    Y=[[Z]*9 for _ in range(9)]
    for i,r in enumerate(theta_mat(P,n,A,A+D,T+1)):Y[i][:3]=r
    p0,n0,a0,l0,t0=f0
    for i,r in enumerate(theta_mat(2*hh+1+p0,n0,hh+a0,2*hh+l0,4*hh+2+t0)):Y[6+i][6:]=r
    Y[3][0]=L*T;Y[3][1]=L
    Y[4][0]=-L*K*n;Y[4][1]=-L*K
    Y[3][3]=-n*X-L*d;Y[3][4]=-ONE
    Y[4][4]=-n*X-L*d;Y[4][5]=-ONE
    Y[5][0]=-(P+2*K+d+A)*Y[4][0]-K*(n+d+A)*Y[3][0]
    Y[5][1]=-(P+2*K+d+A)*Y[4][1]-K*(n+d+A)*Y[3][1]
    Y[5][3]=L*d*(d+A)*K
    Y[5][4]=L*(d*(d+A)+(2*d+A)*K)-X*(n-P)*(D-d)
    Y[5][5]=L*(2*d+A+K)-X*(D-d-n+P)-n*X-L*d
    return Y

def generator(plan):
    lo,paths,f0,M=plan
    k0,p0,n0,a0,b0,d0=lo
    l0=a0+b0;ll=f0[3];tt=f0[4]
    ts=min(k+p-n for k,p,n,a,b,d in set(paths)|{lo})
    assert p0==f0[0] and a0==f0[2]
    Y=system_mat(lo,f0)
    @lru_cache(410)
    def face(p,n,a,l,T):
        # This is the normalized star 3F2, not the unweighted integral.
        if (p,n,a,l,T)==f0:return (ONE,Z,Z)
        if p>p0:src=(p-1,n,a,l,T);r=2*hh+p;sg=1
        elif n>1:src=(p,n-1,a,l,T);r=n-1;sg=1
        elif T<tt:src=(p,n,a,l,T+1);r=4*hh+2+T;sg=1
        elif l<ll:src=(p,n,a,l+1,T);r=2*hh+l;sg=-1
        else:src=(p,n,a-1,l,T);r=hh+a-1;sg=-1
        W=face(*src)
        return tuple(W[j]*r+sg*((-X*L)*W[j].derivative(1)+sum((W[i]*Y[i+6][j+6]for i in range(3)),Z))for j in range(3))
    @lru_cache(256)
    def phi(q,down=False):
        k,p,n,a,b,d=q
        c=(rise(2,1+k0,k-k0)*rise(3,d0,d-d0-int(down))*rise(1,b0,b-b0)
          *rise(2,l0,a+b-l0)*rise(4,2+ts,k+p-n-ts)*L**(d-d0))
        return (Z,)*6+tuple(c*v for v in face(p,n,a,a+b,k+p))
    def op(src,W,mode):
        K,P,n,A,D,d=pars(src)
        s=n+src[5]-d0
        G=phi(src)
        t=1 if mode=='V'else -1
        q=X if t>0 else L
        return tuple(q*(G[j]-d*W[j])+t*((-X*L)*W[j].derivative(1)+s*X*W[j]+sum((W[i]*Y[i][j]for i in range(9)if Y[i][j]),Z))for j in range(9))
    @lru_cache(256)
    def step(q):
        if q==lo:return (Z,)*3+(ONE,)+(Z,)*5
        mode,src=paths[q]
        K,P,n,A,D,d=pars(src)
        W=step(src)
        if mode=='n':return tuple(L*((n-d)*v+w)for v,w in zip(W,phi(src)))
        if mode in ('k','p','d'):
            U=op(src,W,'U')
            if mode=='d':return tuple(v+w for v,w in zip(U,phi(q,True)))
            if mode=='k':return tuple(v*K+t for v,t in zip(W,U))
            return tuple(v*(P-n)-t for v,t in zip(W,U))
        V=op(src,W,'V')
        if mode=='a':return tuple(v*A-t for v,t in zip(W,V))
        assert mode=='b'
        return tuple(v*D+t for v,t in zip(W,V))
    return step,ts

def group_rows(T,debug=False):
    table,plan=prepare(T)
    t=time.monotonic()
    lo,paths,f0,M=plan
    if debug:print('input',len(table),lo,len(paths),f0,flush=True)
    k0,p0,n0,a0,b0,d0=lo
    s0=a0+b0
    p1=max(q[1]for q,s,w in table);s1=max(q[3]+q[4]for q,s,w in table);d1=max(q[-1]for q,s,w in table)
    den=lcm(*(int(v.q)for W in table.values()for v in W.values()))
    off=min(f+u for q,(f,b,u,al,s,v),w in table)
    lbase=min(b-q[2]-q[-1]+d0 for q,(f,b,u,al,s,v),w in table)
    groups=defaultdict(lambda:defaultdict(lambda:Z))
    for (q,(f,b,u,al,s,inv),(hp,l,d)),W in table.items():
        y=hh**hp*rise(1,l,d-l)*X**(f+u-off)*L**(b-q[2]-q[-1]+d0-lbase)
        for (i,c,n),v in W.items():
            w=y*(hh-1)**n*int(v*den)
            for j in range(inv+1):groups[q][i,c,al-u+j,s]+=w*comb(inv,j)*(-1)**j
    if debug:print('grouped',len(groups),sum(len(z)for z in groups.values()),time.monotonic()-t,flush=True)
    return plan,groups,(p1,s1,d1,den,off,lbase)

def exact(T,debug=False):
    plan,groups,(p1,s1,d1,den,off,lbase)=group_rows(T,debug)
    lo,paths,f0,M=plan
    t=time.monotonic()
    step,ts=generator(plan)
    out=defaultdict(lambda:[Z]*9)
    for n0,q in enumerate(sorted(groups,key=lambda r:(r[4],r[3],r[0]-r[5],r[1]-r[2]+r[5],r[5],r[2]))):
        k,p,n,a,b,d=q
        w=rise(2,1+p,p1-p)*rise(2,a+b,s1-a-b)*rise(3,d,d1-d)
        V=step(q)
        for key,c in groups[q].items():
            if not c:continue
            dest=out[key]
            coef=c*w
            for j,g in enumerate(V):
                if g:dest[j]+=g*coef
        if debug and n0%500==499:print('processed',n0,step.cache_info(),time.monotonic()-t,flush=True)
    if debug:print('done',len(out),step.cache_info(),time.monotonic()-t,flush=True)
    step.cache_clear()
    return (lo,f0,ts,p1,s1,d1,den,off,lbase),dict(out)

if __name__=='__main__':
    import sys
    ids=tuple(map(int,sys.argv[1:]))or(138,)
    s=time.monotonic();spec,rows=exact(data(ids),True)
    print('result',spec,len(rows),sum(len(w)for v in rows.values()for w in v),time.monotonic()-s)
