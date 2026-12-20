"""Hard X,Y contribution to the principal part at chi=0; common normalizer attached."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_join import *

def principal(hi=-1,n=12):
    A,B=read(hi,n)
    # The outer slope is chi or chi+1 at y=0 and at most one more of
    # these at the two t endpoints. The corner u,t -> 0 may also produce
    # 3 chi or 3 chi+1, u -> 0 permits 2 chi or 2 chi+1.
    F=interp(A,[(1,0,2),(1,1,2),(2,1,1),(3,1,1)])
    P=interp(B,[(1,0,1),(1,1,1),(2,1,1)])
    T={}
    for (c,p,j),x in F.items():T[('single',c,j-1),p-1]=x
    for ((k,c),p,j),x in P.items():T[(k,c,j-2),p-2]=x
    O=attach(T,hi)
    W={};pieces=defaultdict(list)
    for c in range(7):
        for p in range(-5,hi+1):
            for j in (-3,-2,-1):
                X,Y,Z=[O.get(((a,c,j),p),s.S.Zero)for a in ('single','xy','xt')]
                if j==-3:assert not s.expand(X-2*Y) and not s.expand(X-Z),(c,p,X,Y,Z)
                t=s.expand(X-Y-Z+(Y if j==-3 else 0))
                for name,v in zip(('single','xy','xt','sum'),(X,Y,Z,t)):
                    if v:pieces[name].append([c,p,j,str(v)])
                if t:W[c,p,j]=t
    scope='n=0, m=1, chi=0 principal part. terms=single_X+single_Y-XY-(X+Y)t+XYt. Add both t faces once. Includes the physical b-phase.'
    obj=dict(scope=scope,terms=pieces.pop('sum'),pieces=pieces)
    (results/'v20backm1rv_hardXY.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return W
if __name__=='__main__':
    print(principal())
