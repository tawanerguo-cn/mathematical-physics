"""PP projection of the complete {345,1345,2345} denominator sector.
Analytic m**lambda regularization of an archive-defined 4D fragment only.
"""
import sympy as s
import json
from pure5_archive import kernels,selected,ROOT,orders
from collections import defaultdict
x,y,z,t,g,A,B,h,j,u,v=s.symbols('x y z s g A B h j u v')
def sector():
    K=selected(kernels()[0])
    # Keep y13,y14,y23,y24 free until cancellation of the whole gluon sum.
    vals={'12':g,'13':h,'14':j,'15':A-h-j,'23':u,'24':v,'25':B-u-v}
    entries=defaultdict(lambda:[s.S.Zero]*3)
    for m,(norm,rows) in enumerate(K):
        for den,num in rows:
            idx=tuple(dict(den).get(k,0) for k in ('2345','1345','345'))
            for a in (orders if m!=2 else [orders[0]]):
                mapping=dict(zip('12345',['1','2']+[str(q+1) for q in a]))
                def val(k):return vals[''.join(sorted(mapping[c] for c in k))]
                entries[idx][m]+=sum(s.Rational(c,norm)*s.prod(val(k)**n for k,n in mon) for c,mon in num)
    out={}
    for idx,r in sorted(entries.items()):
        D,P,Q=map(s.expand,r)
        assert not any(expr.has(h,j,u,v) for expr in (D,P,Q))
        out[idx]=[s.expand(x) for x in (Q/24,(P-3*Q)/48,(D-P+2*Q)/96)]
    return out

def rf(a,n):return s.prod(a+k for k in range(n)) if n>=0 else 1/s.prod(a-k for k in range(1,1-n))
def mellin(data):
    # G(s) = pi^2/sin^2(pi s) [R_pole/lambda + R_direct + R_sub + H_{s-1} R_pole]
    out=[[s.S.Zero for _ in range(4)] for _ in range(3)]
    contributions=[]
    for (a,b,d),vec in data.items():
        c=1-d
        for m,f in enumerate(vec):
            if not f:continue
            p=s.Poly(f.subs({A:x-z*x*y,B:y-z*x*y,g:z*x*y}),x,y)
            for (i,j),coef in p.terms():
                l,r=3+i,3+j
                L,R=l+1-a+c,r+1-b+c
                assert L>0 and R>0
                w=coef*rf(1-t,l-1)*rf(1-t,r-1)*rf(t,1-a+c)*rf(t,1-b+c)
                w/=4*s.factorial(L-1)*s.factorial(R-1)*rf(t,1+c)
                if d==2:
                    out[m][0]+=w
                    out[m][2]+=w*(-s.harmonic(L-1)-s.harmonic(R-1)-sum(1/(t-i) for l0 in [a,b] for i in range(1,l0+1)))
                else:
                    out[m][1]+=w
                contributions.append((m,str(coef/4),l,r,a,b,d))
    return [[s.factor(e) for e in row[:3]] for row in out], contributions
if __name__=='__main__':
    data=sector()
    print(data)
    rows,C=mellin(data)
    for row in rows:print(row)
    out={'measure':'dPi5 = 32768 pi^7 dPhi5, x1*x2/2, PP only, no other pair','columns':['FFF','FFA','FAA'],
         'denominator_powers':['1-x','1-y','m'],'sector':[[list(k),list(map(str,v))] for k,v in data.items()],
         'basis':['column','coefficient','alpha','beta','a','b','d'],'MeijerG':C,
         'mellin_rows':['pole','regular_blocks','finite_extra'],
         'mellin':[[str(f) for f in row] for row in rows]}
    (ROOT/'results/pure5_pp.json').write_text(json.dumps(out,indent=2)+'\n')
