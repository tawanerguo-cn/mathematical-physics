"""Correction to the mirrored 01 chart from the two r endpoints only."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrrone_gamma import *
def swapped(H):
    x,y,z,j,l,t,u,v,L,M,q,T,e,c=H
    return y,x,z,j,t,l,u,u-v-q-e-2*c,M,L,q,T,e,c

def extract(H):
    x,y,z,j,l,t,u,v,L,M,q,T,e,c=H
    if v>0:return
    assert v>=-1,H
    # [r^0] at fixed l. E=(1+l)Y+r(X-l*g12)+l*r^2 X.
    y+=e+c;L+=T+e
    if not v:
        yield (x,y,z,j,l,t,u,L),one
    else:
        yield (x,y,z,j,l,t,u+1,L),P([M])
        yield (x,y,z,j,l,t,u,L),P([q])
        yield (x,y,z,j,l,t,u+1,L-1),T-2*b
        yield (x+1,y-1,z,j,l,t,u,L-1),P([e])
        yield (x,y-1,z,j+1,l,t,u+1,L-1),P([-e])
        yield (x,y-1,z,j+1,l,t,u,L),P([-c])

def prepare():
    T=defaultdict(lambda:P([]))
    for k in (2,3):
        for col,rt,h,c in read((0,1),k):
            for term in (h,swapped(h)):
                for (x,y,z,j,l,t,u,L),w in extract(term):
                    if not w:continue
                    for (dz,ds,dx,dy),d in spins(l,t,j):
                        T[k,col,z+dz,x+y+ds,x+dx,y+dy,u,L]+=jet(c*w*d)
    U={key:jet(p)for key,p in T.items()if jet(p)}
    print('01 correction',len(U),flush=True)
    return U

@cache
def shifts(z,m,x,y,slope=False):
    A=mul(bubble(x,y,1,0),outer(z,m,0,1))
    B=mul(bubble(x,y,0,1),outer(z,m,0,1))
    C=mul(bubble(x,y,1,1),outer(z,m,0,2))
    # <a/c> = 1 - <w2/w1> = -13/24, <c/a> = 1/2.
    if slope:return at(A,1)/2,-at(A,2)/2
    return at(A,1)*Q(37,48)-at(B,1)/2,at(C,2)/4-at(A,2)*Q(61,48)

def evaluate(T,slope=False):
    shifts.cache_clear()
    S=defaultdict(lambda:P([]))
    for (k,col,z,m,x,y,u,p),num in T.items():
        if z>=0:continue
        A,B=shifts(z,m,x,y,slope)
        L=beta(u,p)
        S[k,col]+=jet(num*(at(L,0)*A+at(L,-1)*B))
    return S
if __name__=='__main__':
    expand('01',evaluate,prepare())
