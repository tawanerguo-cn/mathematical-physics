"""Weight filtration certificates for the one-triple RR cluster.

Read the unshifted trace, include every deletion of negative edges, and never
truncate the available powers in the numerator or in any exterior mass.
"""
from v20rfguard import guard
if __name__=='__main__':guard(870)
from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations
from v20rfour import base_rows,results
from v20rfglobal_paths import verify,reduce1,deg,getset,ring
from v20rfthirteen import emit

def legs(m):
    return {i for i in range(4)if m>>i&1}
def powerset(p):
    for n in range(1+len(p)):yield from combinations(p,n)

def term_class(p,X,D,I,J):
    """X,D are the base row. p is the surviving support after the shifts."""
    if not p:return ('free',2,(),0)
    if p==(4,):return ('pair',2,(),0)
    if 4 in p:
        if len(p)==3:return ('cycle',0,(),0)
        j=p[0];b=3-j%2
        assert D[j]==D[4]==-1
        g=X[b]-D[b-2]-D[b]-D[4]
        return ('chain',b,(j//2,),g)
    active={i%2 for i in p}
    if len(active)==1:
        inner=next(iter(active))
        return ('free',3-inner,tuple(i//2 for i in p),0)
    for a in (0,1):
        for j in p:
            if j//2!=a:continue
            b=j%2+2
            if sum(i%2==j%2 for i in p)!=1:continue
            if any((a in legs(m))!=(b in legs(m))for m in J):continue
            g=X[b]-D[b-2]-D[b]-D[4]
            if g<0:continue
            if a==0 and X[0]<-2:continue
            if a==1 and (len(I)!=2 or 3+X[1]-len(I)<0 or D[j]!=-1):continue
            return ('to0' if a==0 else 'to1',b,tuple(i//2 for i in p if i!=j),g)
    raise ValueError(('no transfer',I,p,J,X,D))

def survey():
    table=Counter();totals=Counter();shapes=set()
    for j,I,J,G in base_rows():
        if set(I)!={13,15}:continue
        assert I.count(13)in (1,2)
        for c,z,X,D,n,d in G:
            assert min(D)>=-2
            P=tuple(i for i,e in enumerate(D)if e<0)
            for p in powerset(P):
                for i in (0,1):
                    if i in p and i+2 in p:assert D[i]==D[i+2]==-1
                kind,b,angular,g=term_class(p,X,D,I,J)
                if kind=='cycle':
                    angular=p
                if kind=='chain':
                    angular=(*angular,int(g<0 or (len(set(J))==2 and b in legs(max(J)^min(J)))))
                if p==P:totals[kind]+=1
                B=tuple(sorted(set(J)))
                if len(B)>1:assert len(B)==2 and B[0]&B[1]==B[0]and (B[0]^B[1]).bit_count()==1
                label=(I,p,B,kind,b,angular)
                table[label]+=1
                for m in B or (0,):shapes.add((p,m))
    return table,totals,shapes

def masks(b,m):
    if b==2:return m
    return (m&3)|((m&4)<<1)|((m&8)>>1)

def simplex(form,choice):
    """Three positive variables as homogeneous lengths, with common sum den."""
    s,u=ring().gens()[:2]
    if form==0:R=(s*(1+u),u,1+0*u)
    elif form==1:R=(s,u,1+0*u)
    else:R=(s,u,s*u)
    return tuple(R[i]for i in choice)

def kernels(spec):
    kind,m,ang=spec
    t,w=ring().gens()[2:4]
    s,u=ring().gens()[:2]
    if spec==('chain',6,(0,0)):
        l=ring().gens()[4]
        x,y,r=u,1+s,s*u
        H=x+y+r
        e=t*(x+r)
        Y=y+w*H
        F=[x,y,r,H,x+y,x+r,H+e,Y,H+e+H*w,1+l,(1+l)*(Y+e)+r*l]
        yield ('six',),getset(F),1
        return
    if kind=='pair':
        for direction in (0,1):
            x,y=(s,1+0*s)[::1-2*direction]
            H=x+y
            for a in (H,x,y):
                r,e=a*u,a*t
                for c in (H,x,y,a):
                    Y=y+w*c
                    X=(x,Y,e,r)
                    yield (direction,str(a),str(c)),getset([H,r+e,H+r+e,Y,sum(X),sum(X[i] for i in legs(m))]),None
        return
    for form in (0,1):
        for perm in [(1,2,0),(2,1,0)]:
            x,y,r=simplex(form,perm)
            H=x+y+r
            for a in (H,x+y,x,y,r):
                e=t*a
                for c in (H,x,y,r,a):
                    Y=y+w*c
                    X=(x,Y,e,r)
                    F=[H,x,y,r,x+y,H+e,Y,sum(X),sum(X[i]for i in legs(m))]
                    if kind=='chain':
                        l=ring().gens()[4]
                        D=1+l
                        X=(x*D,Y*D,e*D+r*l,r)
                        F=[H,x,y,r,x+y,H+e,Y,sum(X),sum(X[i]for i in legs(m)),D]
                        if ang[1]:F.append(X[2])
                        F.append(x+r if not ang[0]else y+r)
                        yield (form,perm,str(a),str(c)),getset(F),0
                        continue
                    if 0 in ang:F.append(x+r)
                    if 1 in ang:F.append(y+r)
                    yield (form,perm,str(a),str(c)),getset(F),0

@lru_cache(6000)
def step(K,t):
    if any(deg(f)[t]>1 for f in K):return None
    return reduce1(K,t)

def trace(K,A):
    for t in A:
        K=step(K,t)
        if K is None:return False
    return not K

@lru_cache(None)
def plan(spec):
    alt=None
    for chart,K,early in kernels(spec):
        for A in permutations((4,3,2,0,1)if spec[0]=='chain'else (3,2,0,1)):
            if early is not None and A.index(early)>A.index(1-early):continue
            if not trace(K,A):continue
            path=verify(K,A)
            letters={z for r in path for G in r['letters']for z in G}
            if not letters<={'1','-1'}:continue
            value=dict(chart=chart,axes=A,signed='1'in letters,layers=path)
            if not value['signed'] or spec[0]=='chain':return value
            if alt is None:alt=value
    return alt

def specs(L):
    I,p,B,kind,b,ang=L
    if kind=='cycle':return
    for m in B or (0,):
        mask=masks(b,m)
        if kind=='chain' and mask==6 and ang==(0,1):
            # C and Y+C have integral powers. Separate them before any IBP.
            yield ('chain',6,(0,0))
            yield ('chain',0,(0,1))
        else:
            yield (kind if kind in ('pair','chain')else 'star',mask,ang)

def main():
    T,n,shapes=survey()
    print('source',sum(n.values()),n,len(T),flush=True)
    allspec=sorted({r for L in T for r in specs(L)})
    paths=[]
    for u in allspec:
        z=plan(u)
        print(u,'fail'if z is None else (z['axes'],z['signed']),flush=True)
        paths.append((u,z))
    print('coverage',len(paths),'missing',[q for q,v in paths if not v],flush=True)
    if all(z for u,z in paths):
        emit(results/'v20w13.json',dict(rows=n,keys=[[*k,v]for k,v in sorted(T.items())],paths=paths))
if __name__=='__main__':main()
