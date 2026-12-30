"""Simultaneous elimination of both detector sides of the RR m=1 generating function.
L/H denote the detector-free and detector-containing endpoint of a matched edge.
All masks, original source words and group ids keep the physical input order.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
from collections import Counter,defaultdict
from itertools import combinations,product,permutations
from math import comb,prod,factorial
from pathlib import Path
from functools import lru_cache
from hashlib import sha256
from flint import fmpq as Q
import json
results=Path(__file__).resolve().parents[1]/'results'
source=results/'v20rhardall_bound.json'
target=results/'v20rhardgen.json'
def sha(path):return sha256(path.read_bytes()).hexdigest()
def save(file,payload):
    t=file.with_suffix('.part')
    t.write_text(json.dumps(payload,separators=(',',':'),ensure_ascii=False)+'\n',encoding='utf8')
    t.replace(file)
@lru_cache(1)
def data():
    return json.loads(source.read_text(encoding='utf8'))['groups']
def match(ext):
    """Maximise eliminated dimensions, then minimise shorter matrix side, then branches."""
    e=tuple(sorted(set(ext)-{3}));count=Counter(ext)
    choices=[(x,x+a,a)for x in e for a in (1,2)if not x&a and x+a in e]
    choices.extend((0,x,x&3)for x in e if (x>>2).bit_count()==1 and x&3 in (1,2))
    best=None
    for m in range(len(choices)+1):
        for L in combinations(choices,m):
            used=[v for l,h,a in L for v in (l,h)if v]
            if len(set(used))!=len(used):continue
            def sidekey(G):
                return len(G),sum(count[l]+count[h]-1-int(l!=0)for l,h in G)
            U,V=sorted((tuple((l,h)for l,h,k in L if k==a)for a in (1,2)),key=sidekey)
            score=(-m,len(U),sum(int(l!=0)for l,h,a in L),sidekey(U)[1])
            if not best or score<best[0]:best=(score,U,V)
    _,U,V=best
    free=tuple(j for j in e if not any(j in t for t in U+V))
    rest=tuple(l for l,h in U+V if l)+free
    return dict(U=U,V=V,free=free,rest=rest,ext=tuple(ext),k=ext.count(3),d=len(rest)+2)
def endoptions(ext,l,h):
    """(mask at this endpoint, shape, power of total mass, coefficient)."""
    m=ext.count(h)-1
    if not l:return [(0,m+1,0,Q(1,factorial(m)))]
    j=ext.count(l)-1;n=factorial(m)*factorial(j)
    return [(l,1+m+w,j-w,Q((-1)**w*comb(j,w),n))for w in range(j+1)]+[
          (h,1+j+w,m-w,Q((-1)**(j+1)*comb(m,w),n))for w in range(m+1)]
def kernels(plan):
    e=plan['ext'];U,V=plan['U'],plan['V'];s=len(U)
    free=tuple((i,e.count(i)-1)for i in plan['free'])
    for T in product(*(endoptions(e,l,h)for l,h in U+V)):
        chosen=tuple(a[0]for a in T)
        powers=tuple((lh[0],t[2])for lh,t in zip(U+V,T)if lh[0])+free
        factor=prod((t[3]for t in T),start=Q(1))/prod(factorial(j)for i,j in free)
        yield dict(chosen=chosen,powers=powers,factor=factor,l=tuple(t[1]for t in T[:s]),r=tuple(t[1]for t in T[s:]))
def massmap(plan,kernel,t,variables):
    """The width of each finite edge (l,h) is stored under its lower mask l."""
    out={j:t[j]for j in plan['free']}
    for (l,h),end,q in zip(plan['U']+plan['V'],kernel['chosen'],variables,strict=True):
        if not l:out[h]=q
        else:
            out[h]=q+(t[l]if end==h else 0)
            out[l]=t[l]-out[h]
    return out
edges=tuple(combinations(range(5),2))
perms=tuple((perm,(-1)**sum(a>b for a,b in combinations(perm,2)))for perm in permutations(range(4)))
def angular(r,t,xi):
    """Return D and the constant and linear coefficients in x of K before taking sources."""
    legs=(2,3,4);R=sum(r.values())
    w={(i,j):u+sum(z for k,z in t.items()if k>>i&1 and k>>j&1)for (i,j),u in zip(edges,xi,strict=True)}
    def W(i,j):return w[min(i,j),max(i,j)]if i!=j else 0
    A,B=[R+sum(r[i]*W(a,i)for i in legs)for a in (0,1)]
    D=sum(r[i]*prod(1+W(i,j)for j in legs if j!=i)for i in legs)
    M=[[(R+sum(r[k]*W(i,k)for k in legs) if i==j else -r[j]*W(i,j))for j in legs]+[W(0,i)]for i in legs]
    M.append([-r[i]*W(1,i)for i in legs]+[W(0,1)])
    V=sum(sign*prod(M[i][j]for i,j in enumerate(perm))for perm,sign in perms)
    return D,D*A*B,V
def block(plan,kernel,r,t,xi,validate=True):
    m=len(plan['U']);n=len(plan['V']);s=m+n
    def value(*indices):
        z=[int(i in indices)for i in range(s)]
        return angular(r,massmap(plan,kernel,t,z),xi)
    D,a,b=value();p=(a,b)
    U=[tuple(w-y for w,y in zip(value(i)[1:],p)) for i in range(s)]
    C=[[tuple(w-y-f-g for w,y,f,g in zip(value(i,j+m)[1:],p,U[i],U[j+m]))for j in range(n)]for i in range(m)]
    if validate:
        assert all(C[i][j][0]*p[0]==U[i][0]*U[j+m][0] for i in range(m)for j in range(n))
        assert D>0 and a>0 and all(u[0]>0 for u in U)
        z=tuple(Q(j+1,7)for j in range(s))
        test=angular(r,massmap(plan,kernel,t,z),xi)
        assert test[0]==D and all(test[h+1]==p[h]+sum(u[h]*y for u,y in zip(U,z))+
                sum(C[i][j][h]*z[i]*z[j+m]for i in range(m)for j in range(n))for h in (0,1))
    return D,p,U[:m],U[m:],C
def sample(plan,seed=0,source_on=True):
    r={2:Q(2,7)+seed,3:Q(3,5),4:Q(1)}
    t={a:Q(j+1,j+7)+seed for j,a in enumerate(plan['rest'])}
    xi=tuple(Q(i*i+1,97+seed) if source_on else Q(0) for i in range(10))
    return r,t,xi
def degrees(plan,f):
    return sum(1 for a in plan['U']+plan['V'] if a[0]),sum(sum(h)>=3-plan['k'] for h in (f['l'],f['r']))
def run():
    hist=Counter();sizes=Counter();orders=Counter();poles=Counter();branchcount=0;total=0
    records=[]
    for g in data():
        pl=match(g['masks']);d=pl['d'];hist[d]+=1
        sizes[len(pl['U']),len(pl['V'])]+=1
        r,t,xi=sample(pl)
        assert d<=6 and len(pl['U'])<=2 and len(pl['U'])*len(pl['V'])<=6
        count=0;sig=set()
        for k in kernels(pl):
            D,p,U,V,C=block(pl,k,r,t,xi)
            assert all(j>=0 for i,j in k['powers'])
            if len(U)==2:assert k['l']==(1,1)and (len(V)==2 or k['r']==(1,1,1))
            orders[k['l'],k['r']]+=1
            _,s=degrees(pl,k);poles[d+s]+=1
            count+=1;sig.add(k['chosen'])
        assert len(sig)==2**sum(int(l!=0)for l,h in pl['U']+pl['V'])
        branchcount+=len(sig);total+=count
        records.append(dict(id=g['id'],**pl,terms=count,endpoints=len(sig)))
    summary=dict(dimensions=hist,short_long={str(k):v for k,v in sorted(sizes.items())},
                 max_contour_poles=poles,shapes={str(k):v for k,v in sorted(orders.items())},
                 endpoints=branchcount,terms=total,rows=sum(g['records']for g in data()))
    save(target,dict(source_sha256=sha(source),summary=summary,groups=records))
    print(json.dumps(summary,indent=1),flush=True)
if __name__=='__main__':run()
