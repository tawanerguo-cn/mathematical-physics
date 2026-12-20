"""Fixed total parent precision for the seven requested I=(13,15) tree topologies."""
from v20jthirteen import *
from v20tree import ring,Mat,Q,fkey,add,pp,Rat,prod
from v20star import rise
from math import factorial
from v20raychoose import getset,next_all,flags,split
ctx.cap=max(ctx.cap,14)
jobs0={64:((0,1),(7,)),67:((0,1),(5,7)),76:((0,1),(6,)),74:((1,2),(6,7)),86:((1,2),(7,)),94:((1,2),(6,)),24:((1,),(6,14))}
jobs0={i:((13,15),*q)for i,q in jobs0.items()}

def dataset(i):
    return {c:cases(c)[jobs0[i]]for c in range(3)if jobs0[i]in cases(c)}

def inspect():
    for i,k in jobs0.items():
        data=dataset(i)
        print(i,k,list(map(len,data.values())))
        allk=set()
        for c,t in data.items():
            S=Star(*k)
            D,T=S.lean(S.expression(c,t))
            for j,k0 in enumerate(Set(D).keys):allk.add((str(pp(k0)),D[k0][0,0]))
        print(sorted(allk))
def path(i,c):
    return results/f'v20jetF13_jr_{LABELS[c]}.json'
def emit(i,data):
    for c,v in data.items():
        f=path(i,c)
        D=json.loads(f.read_text(encoding='utf8'))if f.exists()else dict(rows=[])
        D['rows']=[w for w in D['rows']if rowkey(w)!=jobs0[i]]+[v]
        f.write_text(json.dumps(D,indent=1)+'\n',encoding='utf8')

def paths0(K,modes):
    def search(K,M):
        if not M:
            yield (),()
            return
        for j in M:
            U=next_all(K,j)
            if U is None:continue
            R,L=U
            for p,c in search(L,M-{j}):
                if all(y==1 for g in flags([split(k,j)for k in R],p)for i,y in g):
                    yield (j,)+p,(len(R),)+c
    return sorted(search(K,set(modes)),key=lambda v:(prod(v[1]),v[1]))

def chart0(i):
    x,y,r,s,u,v,t,a,d,c=ring().gens()[:10]
    X=1+x;A=1+a;B=1+d
    T=1+r+s
    common=[X,A,T,u+1]
    M=[0,2,3,4,7]
    if i in (64,67): common += [T*X+u,(r*X+1+u)*A+x*a]
    if i==67:common+=[r*X*A+x*a]
    if i==76:common += [T*X+u,(r*X+1+u)*A+x,r*X*A+x]
    if i in (74,86,94):
        common+=[T*X*B+u*d]
        if i in (74,94):common+=[(r*X+1)*B+u*d]
        if i in (74,86):
            common+=[B,(r*X+1)*A*B+u*d*A+x*a*B]
            M+=[8]
        else:common+=[B];M[-1]=8;common.remove(A)
    return getset(common),M

if __name__=='__main__':
    for i in (64,67,76,74,86,94):
        K,M=chart0(i)
        T=paths0(K,M)
        print(i,len(T),T[:2])
