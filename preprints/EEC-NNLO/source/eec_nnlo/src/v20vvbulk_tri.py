"""Connected two-scale triangles s_A subset s_B. Exact CDR tensor coefficients."""
from v20vvbulk import *
from math import comb
path=root/'results'/'v20vvbulk_tri.json.gz'
select={(1,2),(2,1),(1,3),(3,1)}
@lru_cache(None)
def factors2(m,alpha,d):
    B=Poly([0,1]);i,j,k=alpha
    p=-Poly([4,2])**d;q=Poly([1])
    for x,h in ((-B,1-m),(1+B,i+m-1),(1+B,j+k+m)):
        for a in range(h):p*=x+a
        for a in range(-h):q*=x-1-a
    for a in range(i+j+k+2*m):q*=1+2*B+a
    while not q[0]:
        assert not p[0]
        p,q=p.right_shift(1),q.right_shift(1)
    v=[]
    for a in range(5):
        v.append((p[a]-sum(v[j]*q[a-j]for j in range(a)))/q[0])
    return Poly(v)

@lru_cache(None)
def labelled(A,B):
    ret=[]
    for p in permutations(range(4)):
        if perm(A,p)!=(1<<A.bit_count())-1 or perm(B,p)!=(1<<B.bit_count())-1:continue
        ix=[masks.index(perm(m,p))for m in masks]
        ret.append(tuple(ix.index(i)for i in range(10)))
    return ret

def shift(merged,col,k,M,m,alpha,d,p,w,coeff=factors2):
    A,B=M[1:]
    if k[0]==1:
        A ^= B
        alpha=alpha[::-1]
    assert A.bit_count()+1==B.bit_count()
    P=list(p)
    if B!=15:P[masks.index(B)]-=1-m
    e=min(tuple(P[i]for i in h)for h in labelled(A,B))
    i,j,k=alpha
    merged[col,A.bit_count(),e,(j,k,m)]+=coeff(m,alpha,d)*w

def masters(data,r):
    out=defaultdict(Poly)
    for (c,l,e,(j,k,m)),x in data.items():
        if l!=r:continue
        v=Poly(list(x))
        if m==0:
            for h in range(k+1):out[c,e,j+h]+=(-1)**h*comb(k,h)*v
        else:
            assert j==k==0 and m==1
            out[c,e,0]+=v
            out[c,e,1]-=v
            ep=list(e)
            ep[0 if r==2 else 6]+=1
            if r==2:ep[6]-=1
            out[c,tuple(ep),1]+=v
    return {k:v for k,v in out.items()if v}

def triseries(data,l):
    tab=defaultdict(lambda:defaultdict(Q))
    for (c,e,h),v in masters(data,l).items():
        for o in labelled((1<<l)-1,(1<<(l+1))-1):
            ep=tuple(e[i]for i in o)
            for j in range(5):
                tab[ep][6*h+colors.index(c),j]+=v[j]/4
    return {e:{k:x for k,x in d.items()if x}for e,d in tab.items()if any(d.values())}

def triorient(l):
    out=[]
    for q in combinations(range(4),l):
        unused=tuple(i for i in range(4)if i not in q)
        for tail in permutations(unused):
            p=q+tail
            out.append(tuple(masks.index(perm(m,p))for m in masks))
    return out

def readtri():
    with gzip.open(path,'rt',encoding='utf-8')as f:
        return {(c,r,tuple(e),tuple(t)):tuple(map(Q,x))for c,r,e,t,x in json.load(f)['terms']}

if __name__=='__main__':
    groups,counts,ids=pack(select)
    data=reduce_rows(groups,other=shift)
    with gzip.open(path,'wt',encoding='utf-8')as f:
        json.dump(dict(ids=ids,terms=[(*key,list(map(str,v)))for key,v in sorted(data.items())]),f)
    print(len(ids),len(groups),len(data))
    for r in (2,3):
        print(r,Counter(t for c,l,e,t in data if l==r))
        E=np.array(list(set(e for c,l,e,t in data if l==r)))
        W,H=powers()
        print(len(E),E.min(0),E.max(0),np.stack([(E@h+w).min(0)for w,h in zip(W,H)]).min(0))
