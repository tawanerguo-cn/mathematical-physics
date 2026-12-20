"""Lower-dimensional residues for converting iterated x,y finite parts.
Use the independent rapidity-gap source selection and keep all transverse
powers, including terms annihilated only when no logarithm is inserted.
"""
from v20rfguard import guard
if __name__=='__main__':guard(860)
from v20backrad_rvwide import *
from v20backr2_chart import families,key as canonical
from itertools import chain
from v20input import save_lines
import sys

@cache
def flips():
    out=defaultdict(dict)
    for i,j,kind,n,p,N,M in families():
        if kind!='T':continue
        (_,A),rev,sw=canonical(kind,N,M)
        assert p[0]not in out[i]
        out[i][p[0]]=1-2*((p[2]-2)^sw)
    return {i:(x.get(0),x.get(1))for i,x in out.items()}

@lru_cache(26000)
def derivative(u,ext,powers,k,rem):
    # Return coefficients of lambda when Q^lambda multiplies the integrand.
    # Q0^lambda is kept outside. The degree in lambda is at most 2.
    assert max(rem)<=1 and sum(rem)<=2
    values=defaultdict(lambda:[P([]),P([]),P([])])
    for j in range(sum(rem)+1):
        ans=outkernel(u,ext,powers,-3+j,k,rem)
        for gap,raw in ans.items():
            for h,q0 in raw:values[gap,h][j]=q0
    D=defaultdict(list)
    for (gap,h),(v,w,d) in values.items():
        if sum(rem)==2:
            f=(4*w-3*v-d)/2
            g=(v-2*w+d)/2
        else:
            f=w-v if sum(rem)else P([])
            g=P([])
        assert not f[0] and not g[0] and not g[1]
        D[gap].append((h,(v,P(f.coeffs()[1:]),P(g.coeffs()[2:]))))
    return dict(D)

def output(u,k,extra=False):
    prefix='extra_'if extra else''
    return results/f'v20backr2_face_{prefix}{u}_{k}.jsonl.gz'
def basis_full(raw):
    for (col,h,sh,l,flip),terms0 in raw.items():
        if not any(terms0):continue
        X,Y,Z,g,t,j,R,U,A,C=h
        assert Z==t==j==0
        for (a0,b0),w in polyXY(g,0,0).items():
            yield (col,sh,l,X+a0,Y+b0,R,U,A,C,flip),[q*w for q in terms0]

def run(only=None,extra=False):
    from v20backr2_extra import more
    plans=[tuple(freeplans(e,tuple(M)))for e,M,R0 in getlines('RV')]
    fn=lambda:[P([]),P([]),P([])]
    out=defaultdict(lambda:defaultdict(fn));nrows=Counter()
    tm=time.monotonic();prev=-200;srcmax=0;allflips=Counter()
    for i,j,col,Y in (more()if extra else allrows(0)):
        a0,ext,H,u,F,D=plans[i][j]
        if only is not None and u!=only:continue
        U=(Z3,)*len(H)
        base,_=raw_loop(u,H,U,2)
        flip=flips().get(i,())if u==1 else ()
        if u==1:
            allflips[flip]+=1
            assert len(flip)==2 and flip[0] in(-1,1),(i,flip)
            # A scaleless v-hard chart can still have a nonzero logarithm
            # after changing the rapidity gauge. Keep its overlap and use
            # the same order as the u-hard orientation.
            if flip[1]is None:flip=(flip[0],flip[0])
        if i>prev+100:
            print(i,round(time.monotonic()-tm),nrows,[len(o)for o in out.values()],flush=True);prev=i
        for d,lap,e,nu,nb,q in Y:
            L=len(H)-2-lap
            w=P([0]*nb+[Q(q)])
            srcmax=max(srcmax,nb)
            for k in range(1,2+int(min(d[:u]+d[u+1:])>=1)):
                rem=tuple(t+1-k if j0!=u else 0 for j0,t in enumerate(d))
                rr=diff(r,x(2))if u==2 else r
                offset=scaled(rr,k-1-d[u])
                rem0=derivative(u,ext,tuple(e),k,rem)
                for gap,raw in rem0.items():
                    for y,t,l,n in inker(u,H,U,2,L,sum(nu),gap):
                        sh,sc=shape0(base,plus(nu,t))
                        co=w*n*sc
                        if not co:continue
                        for h,q0 in raw:
                            T=out[u,k][col,plus(h,y,offset),sh,l,flip]
                            for j0,a in enumerate(q0):
                                if a:T[j0]+=co*a
                            nrows[u,k]+=1
    print('source degree',srcmax,'flips',allflips)
    for (u,k),raw in list(out.items()):
        L=defaultdict(fn)
        for idx,p in basis_full(raw):
            h=L[idx]
            for n,v in enumerate(p):h[n]+=v
        def lines():
            for key,p in L.items():
                if any(p):
                    yield [key,[[str(a)for a in q.coeffs()]for q in p]]
        save_lines(output(u,k,extra),lines())
        print(u,k,len(raw),len(L),round(time.monotonic()-tm,1),flush=True)
def readone(u,k,extra=False):
    with gzip.open(output(u,k,extra),'rt',encoding='utf8')as f:
        for line in f:
            (col,(l,h,t,I,J),L,X,Y,R0,U,A,C,s),p=json.loads(line)
            yield (col,(l,h,t,tuple(I),tuple(J)),L,X,Y,R0,U,A,C,tuple(s)),tuple(P(list(map(Q,q)))for q in p)
def readface(u,k):
    yield from readone(u,k)
    if output(u,k,True).exists():yield from readone(u,k,True)
if __name__=='__main__':
    if 'extra'in sys.argv:run(extra=True)
    else:
        run(*map(int,sys.argv[1:]))
        run(*map(int,sys.argv[1:]),extra=True)
