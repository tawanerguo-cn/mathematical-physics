"""Exact linear-reduction paths that preserve positive factors and unit flags."""
from v20jetsch import *
@lru_cache(None)
def lead_coefs(a,j):return all(c>0 for f,c in a)
@lru_cache(None)
def next_all(K,j):
    if any(deg(x)[j]>1 for x in K):return
    active=tuple(x for x in K if deg(x)[j])
    R=reduce1(K,j)
    if R is None or any(not lead_coefs(f,0)for f in R):return
    return active,R
@lru_cache(None)
def firsts(K,available,ordered=False,limit=4000):
    if len(available)==1:
        if available[0]<4:yielded=[((),(),())]
        else:yielded=[]
        return yielded
    F=[]
    for j in sorted(available,key=lambda i:(i<4,i==4,i)):
        if j<4 and (sum(i<4 for i in available)<2 or (ordered and max(available)>=4)):continue
        N=next_all(K,j)
        if not N:continue
        active,R=N
        if len(R)>22 or len(active)>8:continue
        for cost,order,rs in firsts(R,tuple(i for i in available if i!=j),ordered,limit):
            if prod(cost)*len(active)>limit:continue
            P=tuple(split(f,j)for f in active)
            if any(c!=1 for u in flags(P,order)for k,c in u):continue
            F.append(((len(active),)+cost,(j,)+order,(len(R),)+rs))
    def key(q):
        c,path,rs=q
        return sum(prod(c[:i+1])*a for i,a in enumerate(rs)),c,path
    return sorted(F,key=key)[:45]
@lru_cache(None)
def paths(I,p,J,scale=True,ordered=True):
    L=(scaled if scale else initial)(I,p,J)
    K=frozenset(k for k in L if len(k)>1)
    M=tuple([*range(4),4,*[7+i for i in p]])
    ans=firsts(K,M,ordered)
    return ans
def coverage():
    d=json.loads((results/'v20jetF13_partition.json').read_text(encoding='utf8'))
    tab=[(tuple(r['I']),tuple(r['p']),tuple(r['J']))for r in d['rows']if r['owner']=='root']
    tab+=sorted(k for k in cases(4)if k[0]in((7,15),(7,15,15)))
    for I,p,J in tab:
        for t,u in [(True,True),(False,True),(True,False),(False,False)]:
            A=paths(I,p,J,t,u)
            if A:break
        print(I,p,J,len(cases(4)[I,p,J]),(t,u),A[0][:2]if A else None,flush=True)
if __name__=='__main__':coverage()
