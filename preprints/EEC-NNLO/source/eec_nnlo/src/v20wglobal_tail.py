"""Three-mass residual and the central-edge radial gauge."""
from v20wglobal_chain import *

def central(key):
    I,P,J=key
    j,=set(P)-{4}
    i,h=ang[j]
    assert i==0 and I==(13,) and J==(6,)
    k=5-h
    X=list(g[:4]);U,L,B=g[4:7]
    X[1]+=L;X[k]+=B
    zx=g[0]+L;zh=g[h]+B
    W=[*X,zx,zh,zx+zh,sum(X),*lift(I,J,X,U)]
    V=tuple(range(7))
    return getset(W),V,V

def cross(key):
    K,V=mixed(*key)
    if key[0]!=2:
        Z=getset([g[4]+g[3]*(1+g[4])])
        assert len(Z)==1 and Z<=K
        K=K-Z
    return K,V
def run3():
    H=stored()
    for tag,key,P in archive():
        if tag in H:continue
        if tag.startswith('m'):
            K,V=cross(key)
            F=source(K,V,None)
            q=paths(F,len(V),target=(0,1,0))
            if q:q=dict(method='omitZ',slots=V,gauge=None,**q)
        else:
            K,V,G=central(key)
            w=find(K,V,G,1)
            q=dict(method='central',parts=[w])if w else None
        if q:H[tag]=q;save(H)
        print(tag,key,'+'if q else'-',len(H),flush=True)
        cleanup()
if __name__=='__main__':
    guard(835)
    run3()
