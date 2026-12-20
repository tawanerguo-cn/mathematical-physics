"""Positive one-face catalogue for the unexpanded m=2 determinant."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_schur import rays,source_rows,cancel,det,F
from v20input import colors,results
from flint import fmpz_mpoly_ctx
from functools import lru_cache
from collections import Counter,defaultdict
import json,math
def supports(E):
    W=sorted(set(E)-{3})
    B={m for m in W if m>=8 and m&4}
    H={m for m in W if (m&24)==24}
    l=[{m for m in W if m&(1<<j)}for j in (0,1)]
    G=[H,B]+l
    pure={5,6}
    if 7 in W:
        pure={7};G.append(B|({5,7}&set(W)))
    return W,G,pure
def connected(S,G):
    if not S:return False
    K={min(S)}
    for _ in S:
        for U in G:
            if K&U:K|=U&S
    return K==S
def forms(E):
    W,G,pure=supports(E)
    yield ('left',()),(0,0,0),1
    yield ('right',()),(0,0,0),1
    for j in sorted(pure):
        assert j in W
        yield ('zero',(j,)),(0,1,0),1
    for q in range(1,1<<len(W)):
        S={m for j,m in enumerate(W)if q>>j&1}
        if not connected(S,G):continue
        outer=set().union(*(U for U in G if not U&S))
        if outer!=set(W)-S:continue
        h,B,j,k,*other=[int(bool(U&S))for U in G]
        D=-h-B;T=-j-k;N=-h-len(pure&S)-sum(other)
        yield ('inf',tuple(sorted(S))),(D,N,T),-2*D+N-3*T
C=fmpz_mpoly_ctx.get(('X','s')+tuple('w'+str(k)for k in range(6)))
X,s,*w=C.gens()
one=C.constant(1)
def minors(E,rev=False):
    W=sorted(set(E)-{3})
    e,u=(1-s,s)if rev else(s,1-s)
    h=e*u;A=[0]*3;D=[0]*3;I=[0]*3;z=0
    for v,q in zip(W,w):
        if v>=8:
            t=e if v&24==24 else 1
            b=u if v&24==24 else 1
            if v&24==24:z+=q
            for j in range(3):
                if v>>j&1:
                    if v&8:A[j]+=t*q
                    if v&16:D[j]+=b*q
        for j,f in enumerate((3,5,6)):
            if (v&f)!=f:continue
            I[j]+=q*(h if v<8 else X*(u if v&24==8 else e if v&24==16 else h))
    p,q,r=I
    a,b,c=A;d,k,l=D
    M=[[1+c+l,-c,-l,q],
       [-X*c,e+X*c+h*z,-h*z,h*X*a],
       [-X*l,-h*z,u+X*l+h*z,h*X*d],
       [-r,-h*b,-h*k,h*p]]
    return (det([row[:3]for row in M[:3]]),det(M),(h*(1+a+d)+q)*(h*(1+b+k)+r))
def profiles(E):
    W=sorted(set(E)-{3})
    P=[list(q.terms())for q in minors(E)]
    Q=[list(q.terms())for q in minors(E,True)]
    for (side,J),vals,beta in forms(E):
        v=vals[1]-vals[0]-vals[2]
        assert v>=0 and beta>0
        data=P if side!='right' else Q
        idx=tuple(W.index(j)+2 for j in J)
        qmin=0
        for f,base,den in zip(data,vals,(1,3,2)):
            costs={}
            for ex,c in f:
                m=int(ex[0])
                p=(sum(int(ex[j]) for j in idx)*(1 if side=='zero'else -1)
                   if idx else int(ex[1])-den)
                costs[m]=min(costs.get(m,999),p)
            assert costs[0]==base,(E,side,J,costs,base)
            for j,p in costs.items():
                if j:qmin=max(qmin,math.ceil((base-p)/j))
        yield (side,J,*vals,beta,v,qmin,qmin-v)
def catalogue():
    masks=defaultdict(set);states=Counter()
    for i,g,k in rays():
        for E,r,c,m,z in source_rows(i,g,20):
            if not z:continue
            e,x=cancel(E,m)
            if 7 not in e and not (5 in e and 6 in e):continue
            p0=3-e.count(3)+x[0]
            n0=20-r
            assert n0==4+sum(x[:3])-sum(u<8 for u in e)
            assert p0>=1
            masks[tuple(sorted(set(e)-{3}))].add(c)
            states[p0,n0]+=1
    return masks,states
def run():
    masks,powers=catalogue()
    rows=[];cnt=Counter();failed=Counter();maxr=0;bp=Counter()
    for E,cols in masks.items():
        L=list(profiles(E))
        assert len(L)>0
        W,_,_=supports(E)
        m=len(W);maxr=max(maxr,len(L))
        direction=[]
        for side,J,D,N,T,beta,v,q,r in L:
            a=1 if side=='left'else -1 if side=='right'else sum(32**(1+W.index(j))for j in J)*(1 if side=='zero'else -1)
            assert all(beta*x!=b*a for x,b in direction)
            direction.append((a,beta))
            cnt[side,r]+=1;bp[beta]+=1
            if r>0:failed[side,J]+=1
        rows.append([E,sorted(cols),L])
    out=dict(incidences=len(masks),largest=maxr,total=sum(cnt.values()),
       counts={str(k):v for k,v in sorted(cnt.items())},beta=dict(bp),p0_n0={str(k):v for k,v in sorted(powers.items())},
       obstruction={str(k):v for k,v in sorted(failed.items())},
       schema=['active masks','colours','faces (side,J,nu_D,nu_N,nu_T,beta,v,q,q-v)'])
    print(out)
    assert max(x[-1] for E,C0,L in rows for x in L)<=1
    out['rows']=rows
    (results/'v20rpair_faces.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
