"""All five leading g5 unresolved residues of the exchange interference."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json,re
from fractions import Fraction
from math import prod
from flint import fmpz_mpoly_ctx
from idt5_scalar import terms,NAMES
from v5ad import statements
from v5ad_limits import functions
ROOT=Path(__file__).resolve().parents[1]
R=fmpz_mpoly_ctx.get(['a','b','c','d','e','f','p','q','r','s','x'])
zero=R.constant(0)
X=R.gens()[-1]
Y={a+b:v for (a,b),v in zip(combinations('1234',2),R.gens())}
Y.update({i+'5':v for i,v in zip('1234',R.gens()[6:10])})
def edge(i,j):return Y[''.join(sorted((i,j)))]
def perm(v,flip):return ''.join(sorted(v.translate(str.maketrans('1234','2143')) if flip else v))
def result(leg):
    den={}
    def tag(f):
        name=str(f)
        den[name]=f
        return name
    @lru_cache(None)
    def mass(v):
        if leg is None:
            if len(v)>2:v=v.replace('5','')
            return sum(edge(i,j) for i,j in combinations(v,2))
        w=zero
        for i,j in combinations(v,2):
            if i==leg and j=='5':continue
            if j=='5':w=w+(1-X)*edge(i,leg)
            elif leg in (i,j):w=w+X*edge(i,j)
            else:w=w+edge(i,j)
        return w
    def real(flip,name):
        g=defaultdict(lambda:zero)
        for powers,n in terms(name).items():
            lim={perm(v,flip):k for v,k in powers}
            pole={v for v in lim if v.endswith('5') and len(v)==2 and (leg is None or v[0]==leg)}
            p=sum(lim[v] for v in pole)
            assert p>=(-2 if leg is None else -1)
            if p!=(-2 if leg is None else -1):continue
            f=R.constant(n)
            d=[]
            for v,k in lim.items():
                if v in pole and leg is not None:continue
                value=mass(v)
                if k>0:f=f*value**k
                else:d.extend([tag(value)]*(-k))
            g[tuple(sorted(d))]+=f
        return g
    def sub(flip):
        # C40(s) = -wt(s)/(2H), H = sum s_ij, wt homogeneous of degree -1.
        code=statements(functions('core/ants.f','C40'),'C40')
        assert code[-3]=='C40=-wt/2.d0/s1234**2'
        vals={'y'+k:Y[perm(k,flip)] for k in Y if not k.endswith('5')}
        g=defaultdict(lambda:zero)
        for line in code[code.index('wt=0d0')+1:-3]:
            d=[]
            def repl(m):
                v=perm(m[1],flip)
                d.extend([tag(sum(edge(i,j) for i,j in combinations(v,2)))]*int(m[2]))
                return '1'
            poly=re.sub(r'y(\d+)\*\*\(-([12])\)',repl,line[6:])
            assert re.fullmatch('[0-9y+*()-]+',poly)
            q=eval(poly,{'__builtins__':{}},vals)
            if leg is None:
                for ij in ['13','24']:
                    i,j=ij
                    key=tuple(sorted(d+[tag(Y[i+'5']),tag(Y[j+'5'])]))
                    g[key]-=4*q*Y[ij]
            else:
                key=tuple(sorted(d+[tag(1-X)]))
                g[key]-=2*q*(1+X**2)
        return g
    def check(g):
        rem={k:v for k,v in g.items() if v}
        n=len(rem)
        d=Counter()
        for k in rem:d|=Counter(k)
        peak=0
        for v in sorted(d,key=lambda x:len(den[x])):
            out=defaultdict(lambda:zero)
            for k,p in rem.items():
                m=d[v]-k.count(v)
                out[tuple(a for a in k if a!=v)]+=p*den[v]**m
            rem={k:p for k,p in out.items() if p}
            peak=max(peak,sum(len(p) for p in rem.values()))
        return dict(groups=n,factors=len(d),peak_terms=peak,residual_terms=len(rem.get((),zero)))
    full=defaultdict(lambda:zero)
    asym=defaultdict(lambda:zero)
    for flip in [False,True]:
        for name in NAMES:
            for k,v in real(flip,name).items():
                if name=='AAAA':full[k]-=v
                else:
                    full[k]+=v
                    asym[k]+=(-v if flip else v)
        for k,v in sub(flip).items():full[k]+=v
    # An exterior physical witness also excludes a multiple of Gram_5.
    # Coordinates in (x,y,z,E), in a frame that need not be the CM frame.
    p=[(1,0,0,1),(-2,0,0,2),(0,3,0,3),(0,0,4,4),(3,4,0,5)]
    vals=[2*(a[3]*b[3]-sum(a[i]*b[i] for i in range(3))) for a,b in combinations(p[:4],2)]
    vals.extend(2*(a[3]*p[4][3]-sum(a[i]*p[4][i] for i in range(3))) for a in p[:4])
    vals.append(Fraction(1,3))
    def value(poly):
        return sum(int(c)*prod(z**int(m) for z,m in zip(vals,exp)) for exp,c in poly.to_dict().items())
    def witness(g):
        dv={k:value(v) for k,v in den.items()}
        return sum((Fraction(value(p))/prod(dv[key] for key in k) for k,p in g.items()),Fraction(0))
    w=witness(asym)
    assert witness(full)==0 and w!=0
    record=dict(symmetric=check(full),twice_literal_shift=check(asym),witness=str(w))
    print(leg,record,flush=True)
    assert record['symmetric']['residual_terms']==0
    assert record['twice_literal_shift']['residual_terms']>0
    return record
if __name__=='__main__':
    res={('C'+leg+'5' if leg else 'S5'):result(leg) for leg in (None,*'1234')}
    (ROOT/'results/v6ab_proof.json').write_text(json.dumps(res,indent=1)+'\n')
