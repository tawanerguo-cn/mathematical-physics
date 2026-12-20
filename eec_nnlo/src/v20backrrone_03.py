"""Both endpoint gaps free. Each ordered element is two Betas and two bubbles."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrrone_gamma import *

def prepare():
    T=defaultdict(lambda:P([]))
    for k in (2,3):
        for col,rt,h,c in read((0,3),k):
            x,z,y,l,j,t,u,v,p,q=h
            y-=v
            for (dz,ds,dx,dy),w in spins(l,t,j):
                T[k,col,z+dz,x+y+ds,x+dx,y+dy,u,p,v,q]+=jet(c*w)
    U={key:jet(p)for key,p in T.items()if jet(p)}
    print('03',len(U),flush=True)
    return U

@lru_cache(20000)
def half(z,m,x,y,u,p,v,q,slope=False):
    A=beta(u,p)
    B=mul(beta(v,q),bubble(x,y,0,-1),outer(z,m,0,-1))
    d=jet(at(A,-1)*at(B,1)+at(A,1)*at(B,-1))
    return d if slope else jet(at(A,0)*at(B,0)+Q(37,24)*d)

def evaluate(T,slope=False):
    half.cache_clear()
    S=defaultdict(lambda:P([]))
    for (k,col,z,m,x,y,u,p,v,q),c in T.items():
        S[k,col]+=jet(c*(half(z,m,x,y,u,p,v,q,slope)+half(z,m,y,x,v,q,u,p,slope))/2)
    return S

if __name__=='__main__':
    expand('03',evaluate,prepare())
