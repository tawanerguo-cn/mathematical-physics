"""Exact finite-D audit of connected single-scale loops independently of angular projection."""
from v20vvbulk import *
from v4loop import Sector,C as Sring,S
from v20vvbulk_build import orientations,rules
from v20vvbulk_run import read as read_json

def rising(x,n):
    return Q(prod(x+i for i in range(n))) if n>=0 else Q(1,prod(x-i for i in range(1,-n+1)))

def check(B=2,triangle=False):
    # D=8: both bubble and one-mass triangle are polynomials in the Feynman simplex.
    D=4+2*B
    def large(n,m,alpha,d):
        u=n-2-m
        q=B*D**d*rising(-B,u)*rising(1+B,alpha[0]-u)*rising(1+B,alpha[-1]-u)
        q*=prod(factorial(k)for k in alpha[1:-1])
        return Poly([q/rising(1+2*B,n+sum(alpha)-2*u-1)])
    from v20vvbulk_tri import select,masters,path,shift,readtri
    groups,count,ids=pack(select if triangle else simple)
    assert sum(count.values())==1363 and len(ids)==(224 if triangle else 417)
    if triangle:
        def factor(m,alpha,d):
            i,j,k=alpha
            return Poly([-D**d*rising(-B,1-m)*rising(1+B,i+m-1)*rising(1+B,j+k+m)/rising(1+2*B,i+j+k+2*m)])
        def reducer(*args):return shift(*args,coeff=factor)
        data=reduce_rows(groups,other=reducer)
    else:
        data=reduce_rows(groups,large)
    with gzip.open(path if triangle else outpath,'rt',encoding='utf-8') as f:
        old=json.load(f)
    assert json.loads(json.dumps(ids))==old['ids']
    if triangle:assert readtri()==reduce_rows(groups,other=shift)
    else:assert read()==reduce_rows(groups)
    values=[(2,3,5,7,11,13),(1,3,5,4,2,7)]
    points=[]
    for sample in values:
        x=[Q(v,sum(sample))for v in sample]
        points.append([sum(x[j]for j in mass(m))for m in masks])
    # Average over all 24 mass relabellings at fixed invariants.
    @lru_cache(None)
    def orbit(e):
        res=[Q(0)for x in points]
        for p in permutations(range(4)):
            order=[masks.index(perm(m,p))for m in masks]
            for j,x in enumerate(points):
                res[j]+=Q(1,24)*prod(x[q]**k for k,q in zip(e,order) if k)
        return res
    def add(v,e,q):
        for j,t in enumerate(orbit(tuple(e))):v[j]+=t*q
    left=defaultdict(lambda:[Q(0),Q(0)])
    right=defaultdict(lambda:[Q(0),Q(0)])
    if triangle:
        from math import comb
        for l in (2,3):
            for (col,e,h),v in masters(data,l).items():
                for j in range(B):
                    exp=list(e)
                    if l==2:exp[6]+=B-j
                    exp[0 if l==2 else 6]+=j
                    w=Q(B*comb(B-1,j)*factorial(h+j)*factorial(B-1-j),factorial(h+B))
                    add(left[col,l],exp,w*v[0])
    else:
        for (col,k,e),v in data.items():
            exp=list(e)
            exp[0 if sum(k)==2 else 6]+=B
            add(left[col,k],exp,v[0])
    # This second path retains the unrelabelled masks, varies the loop rank
    # by explicit polynomial simplex moments, then takes the S4 average.
    sectors={}
    for src,i,col,e,M,tt,k,scale in connected():
        if k not in (select if triangle else simple):continue
        if M not in sectors:sectors[M]=Sector(M,D,None)
        sec=sectors[M]
        P=Sring.constant(0)
        for term in tt:
            w,d,u,E=unpack(term)
            P+=sec.moment(E)*prod(x**n for x,n in zip(S,u))*w*D**d
        for u,v in P.terms():
            E=[(int(u[j])if j<6 else 0)-e.count(m) for j,m in enumerate(masks)]
            add(right[col,max(k)if triangle else k],E,-scale*B*factorial(2*B)*v/factorial(B)**2)
    keys=sorted(set(left)|set(right))
    for key in keys:
        assert left[key]==right[key],(key,left[key],right[key])
    _,checks=rules(readtri()if triangle else read(),triangle)
    assert len(checks)==(256 if triangle else 160)
    return dict(D=D,points=values,blocks=len(keys),exact_nonempty=sum(any(left[key])for key in keys),
                all_zero_residual=True,settings='Gamma(-b) stripped, multiplied by -b Gamma(1+2b)/Gamma(1+b)^2, 24 labellings summed',
                values={str(key):list(map(str,left[key]))for key in keys},charts=len(checks))

if __name__=='__main__':
    t=time.time()
    import sys
    triangle='--tri'in sys.argv
    result=check(triangle=triangle)
    print(result['blocks'],result['exact_nonempty'],time.time()-t,flush=True)
    target='v20vvbulk_tri_test.json' if triangle else 'v20vvbulk_test.json'
    (root/'results'/target).write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
