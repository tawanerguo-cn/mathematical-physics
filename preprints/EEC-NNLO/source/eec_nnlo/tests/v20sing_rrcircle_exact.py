"""A polynomial test for every Fourier numerator supported by the common 18-node rule."""
from sympy import Poly,Rational as Q,QQ_I,I,symbols
from v20sing_rrcircle import ROOT,json,time,audit

z=symbols('z')
def pol(p):return Poly(p,z,domain=QQ_I)
X=pol(z)
def case(roots,phase):
    P=pol(1);D=pol(1)
    assert len(roots)==14
    for a in roots:
        assert (a*a.conjugate()).expand()<1
        P*=pol(z-a);D*=pol(1-z*a.conjugate())
    W=X**4*P-D*phase
    assert W.degree()==18 and W.gcd(W.diff()).degree()==0
    hit=0
    A=X**4*P
    u=D.invert(A)
    v=A.invert(W)*phase
    for k in range(-17,18):
        B=X**(k+17)
        left=((B*u)%A).nth(17)
        right=((B*v)%W).nth(17)
        assert left==right
        hit+=1
    return dict(phase=str(phase),roots=list(map(str,roots)),checked=hit)
if __name__=='__main__':
    real,born,rows=audit()
    report=dict(real=real,born=born,degrees=rows,field='Gaussian rationals',rows=[])
    roots=[(Q(j%5-2,7)+I*Q((j*j+3)%9-4,8))for j in range(14)]
    for a,p in [(roots,Q(3,5)+I*Q(4,5)),([Q(0)]*4+[roots[2]]*6+[roots[0]]*4,-1)]:
        t=time.perf_counter()
        row=case(a,p)
        report['rows'].append(row)
        print(row,time.perf_counter()-t)
    (ROOT/'results/v20sing_rrcircle_exact.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf-8')
