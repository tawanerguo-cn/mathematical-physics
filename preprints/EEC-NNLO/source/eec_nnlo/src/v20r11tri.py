"""NLP homogeneous projection onto the LP conditional Euler kernels."""
from v20r11tri_loop import loop,lp
from v20r11tri_data import COLORS,CHAINS,cache,read,Poly,Q,results
from v20rvjet_ireduce import IEuler
from functools import lru_cache
from collections import defaultdict,Counter
from math import comb
from time import perf_counter
import json,gzip


@lru_cache(None)
def moment(j,f):
    if f>=-2:return lp.angular(j,f,0)
    assert f==-3
    # Invert the quadratic conditional angular recurrence at n=-2.
    n=f+1
    a,c,*_=lp.slope_i(j)
    a*=lp.b;c*=lp.b
    Y=moment(j,n)
    W=lp.plus(lp.mm(Y,1+2*lp.b+2*a+2*n+2*c),lp.qm(Y,-c),
              lp.qm(moment(j,n+1),-(1+2*lp.b+a+n+c)))
    if c:
        W=lp.plus(W,lp.qm(lp.ix(2),c,j=1),
                  *(lp.qm(moment(j,i),c,j=2)for i in range(n,0)))
    return lp.qm(W,1/(a+n),i=-2)


@lru_cache(None)
def angular(j,q,f):
    if q>=0:
        return lp.plus(*(lp.qm(moment(j,i+f),lp.sign(i)*comb(q,i))for i in range(q+1)))
    assert q==-1 and j==1
    # (1-z)^(-1) z^f
    return lp.plus(lp.qm(lp.ix(2),j=-1),
                   *(lp.qm(moment(j,k),1 if f<0 else -1)for k in range(min(0,f),max(0,f))))


def oriented(j,m,Y,Z):
    p,q,f=m;x,y,r=Y
    a,d,z=Z
    assert not a*d
    def one(q,f):
        if d or (q<0 and not a):
            yield 3-j if j else 0,(p,f,q,y,x,r,d,z,m[1]+m[2])
        else:
            yield j,(p,q,f,x,y,r,a,z,m[1]+m[2])
    def split(q,f):
        if q<0 and f<0:
            yield from split(q+1,f)
            yield from split(q,f+1)
        else:yield from one(q,f)
    yield from split(q,f)


def label(c):
    # FFF and FFf name different colour factors on a case-insensitive volume.
    return c if c=='S' else str(COLORS.index(c))+'_'+c


def write_blocks():
    counts=Counter()
    with gzip.open(cache/'input.gz','rt',encoding='utf8')as f:
        files={(c,j):gzip.open(cache/f'{label(c)}_{j}.gz','wt',encoding='utf8')for c in COLORS for j in range(3)}
        try:
            for line in f:
                c,M,j,m,Y,Z,d,nu,eta,p=json.loads(line)
                for det,z in oriented(j,m,Y,Z):
                    assert z[1]>=0 or z[1]==-1 and det==1
                    counts[c,det]+=1
                    files[c,det].write(json.dumps([M,d,nu,eta,z,p])+'\n')
        finally:
            for f in files.values():f.close()
    print('blocks',counts,flush=True)


def block(c,j):
    V=defaultdict(Poly)
    with gzip.open(cache/f'{label(c)}_{j}.gz','rt',encoding='utf8')as f:
        for line in f:
            M,d,nu,eta,t,q=json.loads(line)
            V[(tuple(M),d,tuple(nu),tuple(eta)),tuple(t)]+=Poly([Q(w)for w in q])
    return {k:q for k,q in V.items()if q}


@lru_cache(None)
def loopseries(key):
    g,G,L=loop(*key)
    n,Gn=lp.norm()
    return lp.combine(Gn,G),[(s,i,lp.cv(w*g*n))for (s,i),w in L.items()]


@lru_cache(None)
def angseries(j,q,f):
    return [(k,lp.ss(1)*lp.Series([a for a in v.u.coeffs()],prec=lp.NQ)/
             lp.Series([a for a in v.v.coeffs()],prec=lp.NQ)) for k,v in angular(j,q,f).items()]


def raw(j,items):
    D={}
    for (key,(p,q,f,x,y,r,z0,z2,t)),poly in items:
        x+=int(j!=2);y+=int(j!=1);r+=int(j!=0)
        Y=lp.Series(poly.coeffs(),prec=lp.NQ)
        H=z0+z2
        G,L=loopseries(key)
        for (i,k,h0,h1,l),a in angseries(j,q,f):
            Q0=Y*a
            first=(1+t+r,1+p+x+y-H,i,r,-2-r-x-y+H)
            suff=(0,k+x,y,h0,h1,-z0)
            for delta,u,w in L:
                e=lp.add(first,delta)+suff
                lp.addterm(D,(e,6*l+u,G),w*Q0)
        if len(D)>(45000 if j==1 else 90000):
            yield D
            D={}
    if D:yield D


def first_stream(E,A):
    # The six loop columns never mix in the w integral. Each can be
    # contracted and compacted independently, limiting the largest live dict.
    blocks=defaultdict(dict)
    for (p,k,g),x in A.items():
        if x.length():blocks[k%6,g][p,k,g]=x
    S={}
    for mode in sorted(blocks):
        X=lp.compact(blocks.pop(mode),0)
        Y={}
        for (p,k,g),x in X.items():
            if not x.length():continue
            for (m,y),v in E.reduce(p[6:],k//6).items():
                lp.addterm(Y,(lp.add((*p[:6],0),y),6*m+k%6,g),x*v)
        S.update(lp.compact(Y,1))
    return S


def solve(c,j,show=True,check=False):
    t=perf_counter()
    B=block(c,j)
    print(c,j,'items',len(B),flush=True)
    E=IEuler(j)
    T={}
    for D in raw(j,B.items()):
        print('generated',len(D),round(perf_counter()-t,2),flush=True)
        X=first_stream(E,D)
        for k,v in X.items():lp.addterm(T,k,v)
    print('after w',len(T),round(perf_counter()-t,2),flush=True)
    del B,D,X
    T=lp.compact({(p+(0,),k,g):v for (p,k,g),v in T.items()},1)
    from v20r11tri_stage import middle
    U=middle(E,T)
    from v20r11tri_last import last
    Y=last(E,U)
    V={k:v for k,v in Y.items() if v.length()}
    E.clear()
    print('reduced',len(V),round(perf_counter()-t,2),flush=True)
    try:
        import psutil
        mem=psutil.Process().memory_info()
        print('peak MiB',round(getattr(mem,'peak_wset',mem.rss)/2**20,1),flush=True)
    except ImportError:pass
    fn=cache/f'reduced_{label(c)}_{j}.json'
    if check:
        old=lp.read_reduced(fn)
        assert set(old)==set(V)
        assert all(old[k].coeffs()==v.coeffs()for k,v in V.items())
        print('previous recurrence verified',flush=True)
    else:lp.write_reduced(fn,V)
    return V


if __name__=='__main__':
    import sys
    if len(sys.argv)==1:write_blocks()
    else:solve(sys.argv[1],int(sys.argv[2]))
