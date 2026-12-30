"""A constructive subdivision into monomial cubes for the PS interference."""
from v20ab_hpsmap import *
from itertools import product,combinations
from functools import lru_cache
e0,e1,e2=(1,0,0),(0,1,0),(0,0,1)
polys={'w':w,'v':v,'t':t,'s':s,'R':P,'D':D,'d':d,'M':M,'A':A,
       'a':g*D+s*(A-g),'b':B+s*g,'beta':B*(1-t*t*g)+s*s*g,'y':s*D+t*B*P}
def dot(x,y):return sum(i*j for i,j in zip(x,y))
def det(M):
    (x,y,z),(l,m,n),(a,b,c)=M
    return abs(x*(m*c-n*b)-y*(l*c-n*a)+z*(l*b-m*a))
def ray(u,v,a,b):
    x=tuple(abs(a)*j+abs(b)*i for i,j in zip(u,v))
    d=math.gcd(*x)
    return tuple(i//d for i in x)
def partition(M,p):
    vals=[dot(x,p) for x in M]
    pos=[i for i,c in enumerate(vals) if c>0]
    neg=[i for i,c in enumerate(vals) if c<0]
    if not pos or not neg:return [M]
    if len(pos)>1:pos,neg=neg,pos
    i,j=pos[0],neg[0];k=3-i-j
    P,U,V=M[i],M[j],M[k]
    A=ray(P,U,vals[i],vals[j])
    if vals[k]==0:return [(P,A,V),(A,U,V)]
    B=ray(P,V,vals[i],vals[k])
    return [(P,A,B),(U,A,B),(U,V,B)]
def minimal(f):
    # Pareto-minimal powers for positive monomial rays.
    keep=[]
    for m,c in f.terms():
        p=tuple(map(int,m[:3]))
        if any(all(x<=y for x,y in zip(k,p)) for k in keep):continue
        keep=[k for k in keep if not all(x<=y for x,y in zip(p,k))]
        keep.append(p)
    return tuple(sorted(keep))
def shifted(f,bits):
    # Avoid a full dense multivariate substitution in all variables at once.
    for i,h in enumerate(bits):
        if h:
            q=[w,v,t,z]
            q[i]=1-q[i]
            f=f.compose(*q)
    return f
@lru_cache(None)
def faces(bits):
    return {k:minimal(shifted(f,bits)) for k,f in polys.items()}
def order(powers,axis):
    return min(dot(u,axis) for u in powers)
def make(bits):
    charts=[(e0,e1,e2)]
    for name,pp in faces(bits).items():
        if len(pp)==1:continue
        def refine(M):
            os=[order(pp,x) for x in M]
            if any(all(dot(v,x)==y for x,y in zip(M,os)) for v in pp):return [M]
            for a,b in combinations(pp,2):
                cells=partition(M,tuple(i-j for i,j in zip(a,b)))
                if len(cells)>1:return [x for c in cells for x in refine(c)]
            raise ValueError(name,pp,M)
        charts=[c for M in charts for c in refine(M)]
    from fractions import Fraction
    assert sum(Fraction(det(M),math.prod(sum(v) for v in M)) for M in charts)==1
    return charts
bitslist=list(product(range(2),repeat=3))
def valuations():
    src=json.loads((ROOT/'data/v20ab_hpspol.json').read_text(encoding='utf-8'))
    fan=[dict(corner=b,charts=make(b),powers=faces(b),valuation=[]) for b in bitslist]
    dest=ROOT/'results/v20ab_hpsfan.json'
    for j in range(8):
        n,left,c=strip(j,src[j][0])
        st=time.time()
        for row in fan:
            b=row['corner']
            f=shifted(n,b)
            supp=minimal(f)
            pp=row['powers']
            def val(axis):
                h=order(supp,axis)+sum(order(pp[k],axis) for k in ('w','v','d'))
                return h-sum(q*order(pp[k],axis) for k,q in left.items())+sum(axis)-1
            row['valuation'].append([[val(x) for x in M] for M in row['charts']])
        print('shifts',j,time.time()-st,flush=True)
        dest.write_text(json.dumps(fan,separators=(',',':'))+'\n',encoding='utf-8')
    return fan

if __name__=='__main__':
    import sys
    if 'fan' in sys.argv:
        for b in bitslist:print(b,len(make(b)),make(b))
    else:valuations()
