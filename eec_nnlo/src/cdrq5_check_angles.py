"""Exact moments of the finite J=1 angular tables. Independent Lorentz-Laplace reference."""
from math import factorial,prod
from functools import lru_cache
import json
from cdr_project5 import rows,load
from phase_mom3 import F,beta,ROOT,rat,mp

@lru_cache(None)
def harmonic(n,k):
    return sum((F(1,j**k) for j in range(1,n+1)),F(0))

@lru_cache(None)
def series(h,e,l,r,p):
    """Integral of each Gauss row times z^p. Return a+b*zeta(2); no norm()."""
    assert type(h) is int and h>=1 and p in (0,1,2)
    u=2*h+1
    A=u+l;C=2*u+2*h+r
    # second Beta = B(u, u+2h)
    K=beta(2*h,h)*beta(u,2*h)*beta(u,u+2*h)/(2*beta(h,h))
    assert e<=l and r>=2*l and C>=2*A+2*h
    K*=F(factorial(C-1)*factorial(h-1),factorial(A-1)**2)
    extra=list(range(e+h+p,e+2*h+p))
    top=[i for i in range(1,A) if i not in extra]
    bottom=list(range(A,C))
    more=[i for i in extra if i>=A]
    assert more in ([],[A])
    residues=a=b=F(0)
    for i in bottom:
        num=prod(j-i for j in top)
        den=prod(j-i for j in bottom if j!=i)
        w=K*num/den
        if more and i==A:
            b+=w
            a-=w*harmonic(i-1,2)
            w*=sum((F(1,j-i) for j in top),F(0))-sum((F(1,j-i) for j in bottom if j!=i),F(0))
        elif more:w/=A-i
        residues+=w
        a-=w*harmonic(i-1,1)
    assert residues==0
    return (a,b)

def moment(data,h,p):
    a=b=F(0)
    for (e,l,r),v in data.items():
        x,y=series(h,e,l,r,p)
        a+=x*v;b+=y*v
    return a,b
def evalh(q,h):
    def ev(row):return sum(c*h**j for j,c in enumerate(row))
    return F(ev(q['p']),ev(q['q']))
def encode(y):
    a,b=y
    return dict(one=str(a),zeta2=str(b),decimal=mp.nstr(rat(a)+rat(b)*mp.zeta(2),26))
def verify():
    mp.dps=120
    inc=json.loads((ROOT/'results/cdrq5_all_inc.json').read_text())
    sources={name:load(name) for name in ('g','i','q','s')}
    out={}
    for h in [1,2,3,5,20]:
        volume=prod(beta(2*h,j*h) for j in range(1,4))
        parts={};total={k:[F(0),F(0)] for k in inc['total']}
        for family,tab in sources.items():
            for k in tab['components']:
                name=family+'_'+k
                data=rows(tab,k,F(h))
                m=[moment(data,h,p) for p in range(3)]
                target=evalh(inc['parts'][name],h)*volume/2
                assert m[1]==(target,F(0)),(name,h,m,target)
                v=(m[1][0]-m[2][0],m[1][1]-m[2][1])
                total[k][0]+=v[0];total[k][1]+=v[1]
                parts[name]=dict(moments=list(map(encode,m)),z_one_minus_z=encode(v))
        out[h]=dict(h=h,D=2+2*h,unit_volume_factor=str(volume),parts=parts,
                    total_z_one_minus_z={k:encode(v) for k,v in total.items()})
        print('D',2+2*h,len(parts),'exact first moments OK, z(1-z)',{k:t['decimal'] for k,t in out[h]['total_z_one_minus_z'].items()},flush=True)
    obj=dict(title='J=1 bare finite regulator, phase volume included, norm() omitted. moments = [1,z,z^2], values = one+zeta2*zeta(2).',
             checks=out)
    (ROOT/'results/cdrq5_all_moments.json').write_text(json.dumps(obj,indent=1)+'\n')
if __name__=='__main__':verify()
