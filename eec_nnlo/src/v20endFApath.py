"""Alphabet probes of two overlapping triples 012,023 and the total mass."""
from v20jetr import *
from itertools import product

def seq(P,J,gauge,kind):
    C=ring()
    g=C.gens()
    x,y,r,s,u,v,t,a,d,c,e,w=g
    z=gauge
    base=[x,y,r,s]
    if kind&1:base[1]*=1+v
    if kind&2:base[3]*=1+u
    if kind&4:base[0]*=1+v
    if kind&8:base[2]*=1+u
    base[z]=base[z].subs({str(g[z]):1})
    H=(*base,*g[4:])
    U,F,_=make((7,13,15),P)
    W=[sum(base)]+[sum(base[i]for i in range(4)if (j>>i)&1)for j in J]
    K=getset([U.compose(*H),F.compose(*H),*W])
    modes={0,1,2,3,4,5}-{gauge}|{7+j for j in P}
    return K,modes

@lru_cache(None)
def depth(Z,MD):
    if not MD:return ()
    possible=[]
    for i in MD:
        if any(deg(f)[i]>1 for f in Z):continue
        H=reduce1(Z,i)
        if len(H)>40:continue
        possible.append((len(H),i,H))
    mx=()
    for _,i,H in sorted(possible):
        way=(i,)+depth(H,MD-{i})
        if len(way)>len(mx):mx=way
        if len(way)==len(MD):break
    return mx
def run():
    for P in [(0,1),(0,4),(1,),(4,),(0,2),(0,),()]:
        J=(13,) if any(j in P for j in (1,4)) else (7,)
        choice=[]
        for k,gg in product(range(4),range(4)):
            Z,MD=seq(P,J,gg,k)
            d=depth(Z,frozenset(MD))
            choice.append((len(d),k,gg,d))
        print(P,sorted(choice,reverse=True)[:5],flush=True)
if __name__=='__main__':run()
