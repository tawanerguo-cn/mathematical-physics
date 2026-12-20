"""Collinear one-mass boxes. The Gram-null eikonal gradient removes P.
Keep all triangle boundary terms, including pinches of the end parameters."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_colreduce import *
from heapq import heappop,heappush

@cache
def geometry(G):
    H=cumulative(G)
    a,b,c=(x^y for x,y in zip(H,H[1:]))
    assert sorted((a,b,c))==[2,4,8]
    A,B,C=[factor(S[m])for m in (a^b,b^c,a^c)]
    # w=S^{-1}1/(1^T S^{-1}1) and tau=2U(w)=-AB/(2C).
    f=scale(inv(C),Q(1,2));g=scalar(-1)
    w=tuple(mul(f,r)for r in (scale(B,-1),add(B,C),add(A,C),scale(A,-1)))
    tau=scale(mul(mul(A,B),f),-1)
    h=inv(tau)
    mat={(0,2):inv(A),(1,3):inv(B),(1,2):scale(inv(mul(A,B)),-1)}
    V=tuple(tuple(add(mat.get(tuple(sorted((i,j))),scalar(0)),scale(mul(mul(h,w[i]),w[j]),-1))for j in range(4))for i in range(4))
    d=factor(neg(unit(0)));e=factor(minus(unit(1),unit(0)))
    v=scalar(1);z=scalar(0)
    if a==2:x=v;W=(scale(e,-1),d,z,g)
    elif b==2:x=factor(unit(3 if a==4 else 2));W=(v,scale(d,-1),d,g)
    else:x=z;W=(v,z,scale(d,-1),e)
    return w,tau,V,x,W
def push(D,K,c,J,v,l,t):
    if not t[1]:return
    addterm(D,(c,J,v,l),t)
    key=(-sum(v),-l,c,J,v)
    if key not in K[0]:K[0].add(key);heappush(K[1],key)
def descend(T,G,D,K,c,J,v,l,F,V):
    for i,h in enumerate(V):
        if not h[1]:continue
        q=mul(F,h)
        if v[i]:push(D,K,c,J-1,shift(v,i,-1),l,scale(q,v[i]))
        else:
            H=cut(G,i)
            if not l:H=cumulative(H)
            addterm(T[H],(c,J-1,cut(v,i),l),q)
def lower(G,tab,T,S0):
    w,tau,V,x,W=geometry(G)
    D={};K=(set(),[])
    for key,value in tab.items():push(D,K,*key,value)
    while K[1]:
        u,n,c,J,v=heappop(K[1])
        l=-n
        F=D.pop((c,J,v,l),None)
        if F is None:continue
        if l:
            assert G[0]==1
            if x[1]:
                q=mul(F,inv(x))
                push(D,K,c,J,v,l-1,q)
                descend(T,G,D,K,c,J,v,l,scale(q,-1),W)
            else:descend(T,G,D,K,c,J,v,l+1,F,W)
        elif u:
            i=v.index(max(v));r=shift(v,i,-1)
            push(D,K,c,J,r,0,mul(F,w[i]))
            descend(T,G,D,K,c,J,r,0,F,V[i])
        else:addterm(S0[cumulative(G)],(c,J),F)
    assert not D
def sec(G,S,T):
    # Bring every J to 2. Common b-denominator covers both box and pinches.
    w,tau,*_=geometry(G)
    Jmin=min([2]+[J for c,J in S])
    Jmax=max([2]+[J for c,J in S])
    den=prod((5-2*(J+1)+2*B for J in range(Jmin,2)),start=ONE)
    for k,(p,f)in S.items():S[k]=p,f*den
    V=(0,)*3
    for J in [*range(Jmin,2),*range(Jmax,2,-1)]:
        h=5-2*(J+1 if J<2 else J)+2*B
        for c in range(7):
            F=S.pop((c,J),None)
            if F is None:continue
            if J<2:
                q=F[0],F[1]//h
                assert q[1]*h==F[1]
                addterm(S,(c,J+1),scale(mul(tau,q),-1))
                k=J
            else:
                q=mul(F,inv(tau))
                addterm(S,(c,J-1),scale(q,-h))
                k=J-1
            for i,r in enumerate(w):addterm(T[cumulative(cut(G,i))],(c,k,V,0),mul(q,r))
    return den
def to_ab(G):
    return G[0]^G[2],G[1]^G[3]
def denlist(f):
    assert not any(f.degrees()[:2])
    return list(map(str,[f[(0,0,j)]for j in range(1+int(f.degrees()[2]))]))
def merged(A):
    boxes=defaultdict(dict)
    triangles=defaultdict(dict)
    for G,tab in A:
        print('lower',G,len(tab),usage(),flush=True)
        lower(G,tab,triangles,boxes)
    out=[];T=defaultdict(dict)
    for H,rows in sorted(triangles.items()):
        for (c,J,v,l),(p,w)in rows.items():add_frac(T[H],(c,J,v,l,('1',)),p,w)
    for H,rows in sorted(boxes.items()):
        V=defaultdict(dict)
        den=denlist(sec(H,rows,V))
        print('box',H,len(rows),den,flush=True)
        for c,p,w in clean(rows):
            out.append([*to_ab(H),c[0],p,den,[[list(map(int,m)),str(x)]for m,x in w.terms()]])
        for G,table in V.items():
            for (c,J,v,l),(p,w)in table.items():
                add_frac(T[G],(c,J,v,l,tuple(den)),p,w)
    return out,T
def save(n=1016):
    src=rawread(dst(4))if n==1016 and dst(4).exists()else make(4,n).items()
    out,T=merged(src)
    tab=dict(scope='n=0 m=1, X and Y collinear single residues. J=Gamma(2-b) int U^(b-2), multiply by external [Y (1-Y)^2 t (1-t)]^((q-1)b) norm()/(b*q).',
             factors=['1-Y','Y','t','1-t','1-Y*(1-t)','1-Y*t'],
             mask={'12':'Y','6':'(1-Y)*t','10':'(1-Y)*(1-t)'},
             format='A mask,B mask,color,powers,denominator in b,numerator as [[Y,t,b powers],coefficient]',
             rows=out)
    name='v20backm1rv_box.json'if n==1016 else f'v20backm1rv_box{n}.json'
    (results/name).write_text(json.dumps(tab,separators=(',',':'))+'\n',encoding='utf8')
    print('saved',len(out),len(T),sum(map(len,T.values())),usage(),flush=True)
    save_lines(DST/f'pinch4_{n}.jsonl.gz',payload(T))
if __name__=='__main__':
    import sys
    save(*map(int,sys.argv[1:]))
