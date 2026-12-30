"""Exact constants in the back-to-back Cauchy bound for stripped y*C."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from v20rconv_global import inputs
from v20input import getlines,results
from math import factorial
from fractions import Fraction as Q
from functools import lru_cache
import json,gzip

D=2**141
def cutbound(cut):
    table=json.loads((results/f'v20cones_mellin_{cut}.json').read_text(encoding='utf8'))
    deg=json.loads(gzip.decompress((results/f'v20degrees_mellin_{cut}.json.gz').read_bytes()))
    stat=json.loads((results/f'v20degrees_mellin_{cut}.json').read_text(encoding='utf8'))
    assert stat['twice_largest_mass']<=2**15
    d=v=A=sl=0;den=Q(1);W=0
    for (e,l,V),q,(L,S) in zip(getlines('M'+cut),table['rows'],deg,strict=True):
        n=q[0]
        assert n==len(V[0])and len(V)==len(L)==len(S)
        d=max(d,n);v=max(v,max(abs(i)for p in V for i in p))
        neg=[]
        for x,a,t in zip(V,L,S):
            w=x[1+int(cut=='RR')]
            sl=max(sl,abs(t+w))
            assert abs(w)<=2 and (w or t or a>0)
            if w>0:assert a>=0 and (a or t+w>0)
            if w<0:assert a>=3*w
            neg.append(max(0,-w))
        m=sum(sorted(neg,reverse=True)[:n])
        W=max(W,m)
        A=max(A,sum(sorted((max(0,1-a)for a in L),reverse=True)[:n]))
        inv=max(Q(1),Q(q[-1])-1)*Q(1024,1022)
        assert inv<=8192
        den=max(den,inv**m)
    assert sl<=20 and 4*den<=3*(D-1)
    W0,r,u,m,S=inputs(cut)
    H=10+m+(4+u+r if u else 0)
    C=W0*factorial(d)*v**d*table['simplices']*S**m*2**(6+14*H+19*d+13*A)
    # Three negative cells and the geometric sum, external powers, beta, UV and y shift.
    bound=C*2**(3+5+12+8+2+282)
    return dict(dim=d,entry=v,shifts=A,max_slope=sl,max_weight=W,
                growth_bits=(den.numerator//den.denominator).bit_length(),source_norm=W0,
                source_mass=S,unit_power=H,certificate_bits=bound.bit_length()),bound
@lru_cache(None)
def mx(w):
    if not w:return [1]
    a=mx(w[1:]);v=[0]*(len(a)+1)
    for k in reversed(range(len(v))):
        v[k]=max(a[k-1]if k else 0,(a[k]+(k+1)*v[k+1])if k<len(a)else 0)
    return v
def run():
    out={};H=0
    for c in ['UV','RR','RV']:
        out[c],v=cutbound(c);H+=v
        print(c,out[c],flush=True)
    rows=json.loads(gzip.decompress((results/'v20backvv_words.json.gz').read_bytes()))['rows']
    B=sum(4*sum(abs(Q(z))for z in p)*sum(mx(tuple(w)))for b,c,w,j,k,p in rows)
    V=2**10*(1+int(B))
    out['VV']=dict(rows=len(rows),certificate_bits=V.bit_length())
    out['combined_bits']=(H+V).bit_length()
    assert H+V<=2**2048
    out.update(H=2048,D_exponent2=141,series='y*C(1-y), coefficient of y^n log(y)^j, n>=0')
    print(out['combined_bits'])
    (results/'v20backcoef.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
