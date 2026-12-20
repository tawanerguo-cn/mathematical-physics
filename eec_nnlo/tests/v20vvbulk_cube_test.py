"""Rational-point and integer-dimensional audits, no projection quadrature."""
from v20vvbulk_cube_build import *
from v4loop import Sector,C as Sring,S
from v20vvbulk_run import read as read_json
def check(B=2):
    k=(2,2); D=4+2*B;M=chain(k)
    values=[(2,3,5,7,11,13),(1,3,5,4,2,7)]
    points=[]
    for sample in values:
        x=[Q(v,sum(sample))for v in sample]
        points.append([sum(x[j]for j in mass(m))for m in masks])
    @cache
    def ev(e):
        return [prod(x[j]**i for j,i in enumerate(e)if i)for x in points]
    @cache
    def orbit(e):
        return [sum(v)for v in zip(*(ev(tuple(e[h.index(j)]for j in range(10)))for h in [mapperm(p)for p in permutations(range(4))]))]
    groups,count,ids=pack({k})
    data=readcube(k);assert convert(groups,k)==data
    assert len(ids)==22
    left=defaultdict(lambda:[Q(0),Q(0)])
    right=defaultdict(lambda:[Q(0),Q(0)])
    for (c,m,a,p),v in factor22(data).items():
        for x in product(((0,1,0),(0,2,None),(1,2,5)),repeat=B-1):
            e=list(p);b=list(a)
            for i,j,t in x:
                b[i]+=1;b[j]+=1
                if t is not None:e[t]+=1
            w=v(B)*Q(prod(factorial(i)for i in b),factorial(2+sum(b)))
            for h in images(k):
                q=tuple(e[h.index(i)]for i in range(10))
                for j,y in enumerate(ev(q)):left[labels[c]][j]+=w*y
    sectors={}
    for src,i,col,e,A,tt,l,scale in connected():
        if k!=l:continue
        if A not in sectors:sectors[A]=Sector(A,D,None)
        sec=sectors[A]
        P=Sring.constant(0)
        for term in tt:
            w,d,u,E=unpack(term)
            P+=sec.moment(E)*prod(x**n for x,n in zip(S,u))*w*D**d
        for u,v in P.terms():
            p=tuple((int(u[j])if j<6 else 0)-e.count(m)for j,m in enumerate(masks))
            for j,y in enumerate(orbit(p)):right[col][j]-=scale*v*y/4
    assert left==right,(left,right)
    return dict(D=D,phase_points=values,source_rows=len(ids),colors=list(left),all_zero_residual=True,
                value={c:list(map(str,x))for c,x in left.items()},
                normalization='-1/Gamma(-b) times scalar loop (formal cancellation), 24 labelings /4')
if __name__=='__main__':
    info=check()
    print(info)
    (root/'results/v20vvbulk_cube_test.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')
