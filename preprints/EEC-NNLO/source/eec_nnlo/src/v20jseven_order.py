"""Search a second projective gauge and a different last active coordinate."""
from v20jseven_path import *
from itertools import permutations
from v20jthirteen_axes import transform
from v20jetr import getset

def projected(K,var):
    A=[i for i in var if i not in (4,11)]
    for a,b in permutations(A,2):
        repl,jac=transform((a,b))
        U=getset([P for f in K for P,i in repl(f)]+[a for a,n in jac])
        options=firsts(U,var)
        valid=[(prod(c),o,c)for c,o,r in options if b in o and min(c)]
        if valid:yield (min(valid),(a,b))
def second(k,c,v,kind='fraction'):
    D,E,var=geometry(k,c,v,kind)
    P=paths(D,var);alllegs=set(range(4))
    def extract(u):
        flag,order,score=u
        a=check(D,E,order)
        if len(a['bad'])!=1:return None
        last=next(i for i,t in reversed(list(zip(order,a['bad'][0][0])))if t)
        j,=alllegs-set(order)
        return last,j
    old=extract(P[0])
    return sorted((s,i,o,r)for i,(f,o,s)in enumerate(P)if i and (r:=extract(P[i]))and r!=old)

def scan():
    ctx.cap=max(ctx.cap,14)
    for k,T in sorted(base.domain().items()):
        if len(k[1])!=2:continue
        c=min(T,key=lambda c:len(T[c]))
        mode='fraction' if 4 in k[1]else 'star'
        D,E,var=geometry(k,c,T[c],mode)
        P=paths(D,var)
        if (not P or not P[0][0])and 4 not in k[1]:continue
        Q=sorted(projected(D,var))
        print(k,P[:1],'optional',Q[:4],flush=True)
        if k[1]==(2,4) and not k[2]:print('second',second(k,c,T[c])[:4],flush=True)
if __name__=='__main__':scan()
