"""Four-point Schwinger forest with linear positive energy transfers."""
from v20wglobal import *
from v20tree import Geometry,ang
from v20jetr import ring,getset,pp,deg
from v20rmvglobal_short import search as linear
from v20rfglobal_sum import mul,combine
from itertools import combinations
g=ring().gens()

def shape(P):
    for i in (0,1):
        if {i,i+2}<=set(P):return 'triangle'
    return 'chain'if 4 in P and len(P)>1 else 'forest'

def lift(I,J,x,u):
    if I:
        assert len(I)==1 and I[0]in (7,13)
        w=3 if I[0]==7 else 1
        yield x[w]+u
        yield sum(x)+u
    for h in J:
        v=sum(x[i]for i in range(4)if h>>i&1)
        if I and h>>w&1:v+=u
        yield v

def triangle_chart(key,side):
    I,P,J=key
    i=next(i for i in (0,1)if {i,i+2}<=set(P))
    rem=sorted(set(P)-{i,i+2})
    x=list(g[:4]);u=g[4];L=g[5]
    z=x.copy()
    axes=(0,1,2,3)+((4,)if I else ())
    if rem:
        j,=rem;A,B=ang[j]
        if A==3-i:A,B=B,A
        assert B==3-i
        x[B]+=L;z[A]+=L
        axes+=(5,)
    T=z[0]+z[1]+z[2+i]
    W=[*x,*z,T,sum(x),*lift(I,J,x,u)]
    a,b=g[6:8];X=z[side];Z=z[2+i]
    W.extend([1+b,z[0]+z[1]+X*a,z[0]+z[1]+X*a+Z*(1+a)*(1+b)])
    return getset(W),axes+(6,7),axes

def forest_chart(key,side):
    I,P,J=key
    V=Geometry(I+(15,),P,J,side)
    x,z,w=V.x,V.z,V.w
    U=g[4]
    # All coordinates, including the transfer and U=u*x_w, are projective.
    W=[*x,*z,*w,*V.L,z[0]+z[1],sum(x),*lift(I,J,x,U)]
    return getset(W),V.vars,V.vars

def charts(key):
    _,P,_=key
    name=shape(P)
    if name=='triangle':return [triangle_chart(key,h)for h in (0,1)]
    return [forest_chart(key,h)for h in range(2 if name=='chain'else 1)]

def find(K,V,G,depth=0):
    seen=set()
    for order in [0,1]:
        if order>depth:break
        for gauge in G:
            h=tuple(i for i in V if i!=gauge)
            F=source(K,h,gauge)
            if (F,order)in seen:continue
            seen.add((F,order))
            if order==0:
                z=linear(F,0)
                if z:return dict(slots=h,gauge=gauge,path=''.join(names[j]for j in z))
            else:
                r=paths(F,len(h),target=(0,1,0))
                if r:return dict(slots=h,gauge=gauge,**r)
def solve_leaf(key,depth):
    items=charts(key)
    all0=[]
    for j,(K,V,G)in enumerate(items):
        q=find(K,V,G,depth)
        if q is None:return
        all0.append(q)
    return dict(method=shape(key[1]),parts=all0)
def run(depth=0):
    H=stored();begin=time.time()
    for tag,key,P in archive():
        if tag in H or 'mode'in P:continue
        w=solve_leaf(key,depth)
        if w:H[tag]=w;save(H)
        print(tag,'+'if w else '-',len(H),len(cache),round(time.time()-begin,1),flush=True)
        cleanup()
    print('miss',[tag for tag,k,P in archive()if tag not in H])
if __name__=='__main__':
    guard(835)
    import sys
    run(int(sys.argv[1])if len(sys.argv)>1 else 0)
