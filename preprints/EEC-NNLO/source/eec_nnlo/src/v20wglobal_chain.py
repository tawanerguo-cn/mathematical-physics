"""Two consecutive Gaussian transfers use independent fractions of their common mass."""
from v20wglobal_leaf import *
def fraction(key):
    I,P,J=key
    j,=set(P)-{4}
    r,h=ang[j];k=5-h
    assert h in (2,3)and r in (0,1)
    x,y,r0,s0,u,w,v=g[:7]
    mass=g[h]
    x0=list(g[:4])
    H=1+w
    # Original energy x_h=mass/H, x_k=g[k]+mass*w/H.
    z=g[r]*(1+v)+mass*v
    Z=(x+y)*(1+v)+mass*v
    X=[a*H for a in x0]
    X[h]=mass;X[k]+=mass*w
    W=[1+w,1+v,z,Z,*X,sum(X),*lift(I,J,X,u*H)]
    G=tuple(range(4+len(I)))
    return getset(W),G+(5,6),G

def try_chart(S,tuple_,depth):
    K,V,G=S
    if tuple_:
        i,j=tuple_
        K=combine(K,i,j)
        G=tuple(t for t in G if t!=j)
    return find(K,V,G,depth)

def remaining(key,level=1):
    I,P,J=key
    name=shape(P)
    if name=='chain':
        S=fraction(key)
        q=find(*S,1)
        if q:return dict(method='fraction',parts=[q])
        if level==0:return
    else:S=charts(key)[0]
    K,V,G=S
    for i,j in combinations(G,2):
        H=combine(K,i,j)
        r=tuple(t for t in G if t!=j)
        q=find(H,V,(r[0],),1)
        if q:return dict(method='fraction'if name=='chain'else'forest',sum=[i,j],parts=[q])
        cleanup()

def run2(level):
    H=stored()
    for tag,key,P in archive():
        if tag in H or 'mode'in P:continue
        q=remaining(key,level)
        if q:H[tag]=q;save(H)
        print(tag,key,'+'if q else'-',len(H),q.get('sum')if q else None,flush=True)
        cleanup()

if __name__=='__main__':
    import sys
    guard(840)
    run2(int(sys.argv[1])if len(sys.argv)>1 else 1)
