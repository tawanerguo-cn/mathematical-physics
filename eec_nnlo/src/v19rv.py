from v18rv_geom import *
def components(ext,M):
    groups=[{i}for i in range(4)]
    for m in [*ext,M[-1]]:
        a=[q for q in groups if any(m>>i&1 for i in q)]
        groups=[q for q in groups if q not in a]+[set.union(*a)]
    return sorted(groups,key=len)
def valid():
    for src in files:
        obj=load(files[src])
        assert obj.get("multiplier",[1,1])=={"RVq":[1,1],"RVg":[-1,512],"RVs":[1,512]}[src]
        for i,(c,e,M,tt)in enumerate(obj['rows']):
            if M[-1].bit_count()<2: continue
            g=components(e,M)
            if len(g)>1:
                assert list(map(len,g))==[1,3]
                yield src,i,c,e,M,tt,g
from v4loop import F
from math import prod
import gzip
@lru_cache(None)
def setupn(n):
    R=ctx.get(('p','q','r','a','b','c','d','D'))
    x,y,z,a,b,c,d,D=R.gens()
    s=[x,z,y,(x+z)/2,(x+y)/2,(y+z)/2]
    # edges 01,02,12,03,13,23
    mp=dict(zip([(0,1),(0,2),(1,2),(0,3),(1,3),(2,3)],s))
    g=[mp[e] for e in edges]
    K={2:[a,b],3:[a,b,c],4:[a,b,c,d]}[n]
    L=[sum(K[i+1:]) for i in range(3)]+[0]
    return R,g,K,L,D
def table():
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(F)))
    for src,i,col,e,M,tt,gg in valid():
        v=F(-1,512)if src=='RVg'else F(1)
        # reorder loop chain as 012. singleton last. distinguish (12) and (21) triangles
        chain=[sorted(j for j in range(4)if (x^y)>>j&1)for x,y in zip(M,M[1:])]
        p=sum(chain,[])+sorted(gg[1]-set(sum(chain,[])))+list(gg[0])
        k=tuple(map(len,chain))
        ee=[tuple(sorted((p.index(x),p.index(y))))for x,y in edges]
        ext=[0]*3
        for x in e:
            if x.bit_count()==3: continue
            L=tuple(j for j,u in enumerate(p) if x>>u&1)
            ext[[(0,1),(1,2),(0,2)].index(L)]+=1
        D=groups[k,tuple(ext),col]
        for t in tt:
            w,d,u,E=unpack(t)
            r=tuple(u[ee.index(y)] for y in edges)
            G=tuple([E[0]]+[E[j+1]for j in p])
            assert sum(a for a,b in zip(r,edges)if 3 in b)+G[-1]==1
            D[G][r+(d,)]+=w*v
    print('groups',len(groups),flush=True)
    ans=defaultdict(F)
    for (k,ext,col),rows in groups.items():
        n=len(k)+1; R,g,K,L,D=setupn(n)
        L=[sum(alpha for alpha,j in zip(K,[0,*np.cumsum(k)])if j>i)for i in range(4)]
        U=sum(a*L[i]*L[j]for a,(i,j) in zip(g,edges))
        V=[-sum(x*L[i+j-l]for x,(i,j) in zip(g,edges)if l in (i,j)) for l in range(4)]
        tab=defaultdict(lambda:R.constant(0))
        for G,T in rows.items():
            for u,w in T.items():
                if w:tab[G]+=w*D**u[-1]*prod(x**j for x,j in zip(g,u))
        m=0
        while tab:
            new=defaultdict(lambda:R.constant(0));v=R.constant(0)
            for G,t in tab.items():
                a,*b=G
                v+=t*U**a*prod(x**j for x,j in zip(V,b))
                if a:new[(a-1,*b)]+=t*a*(a-1+D/2+sum(b))/(m+1)
                for x,(i,j)in zip(g,edges):
                    if b[i]*b[j]:
                        B=b.copy();B[i]-=1;B[j]-=1
                        new[(a,*B)]+=t*x*b[i]*b[j]/(m+1)
            for u,w in v.terms():
                p,q,r,A,B,C,H,d=map(int,u)
                p-=ext[0];q-=ext[1];r-=ext[2]
                if k==(1,2):p,q=q,p;A,C=C,A;k1=(2,1)
                else:k1=k
                if k==(1,1,1)and(A,B,p)>(H,C,q):p,q=q,p;A,B,C,H=H,C,B,A
                if k!=(1,1,1):q,r=sorted([q,r])
                ans[col,k1,m,(A,B,C,H),(p,q,r),d]+=w
            m+=1;tab=new
    return [list(u)+[str(v)]for u,v in ans.items() if v]
def main():
    L=table();print(len(L),Counter(tuple(k)for c,k,*v in L))
    with gzip.open(root/'results/v19rv.json.gz','wt')as f:json.dump(L,f)
if __name__=='__main__':main()
