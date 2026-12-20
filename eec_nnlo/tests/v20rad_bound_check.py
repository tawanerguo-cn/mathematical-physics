"""Independent checks of the real-pole products and the interpolation budget."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rad_bound import results,budgets,BETA,RAY,ctx,ball,arb
from v20rad_bound_domains import certificate
from hashlib import sha256
from fractions import Fraction as F
from math import gcd,floor,ceil
import json

def check():
    data=json.loads((results/'v20rad_bound.json').read_text(encoding='utf8'))
    old=json.loads((results/'v20rconv_global.json').read_text(encoding='utf8'))
    C=certificate()
    assert C==json.loads((results/'v20rad_bound_domains.json').read_text(encoding='utf8'))
    assert C['checks']==data['collar_checks']==50
    for cut,expo,choices,counts in [('RR',(16965,15133),1890,1637),
                                    ('RV',(27891,26188),2032,2418),
                                    ('UV',(5289,5289),78,69)]:
        row=data[cut]
        for file,digest in row['hashes'].items():
            assert sha256((results/file).read_bytes()).hexdigest()==digest
        assert sum(row['optimal_twice_degree'].values())==choices
        assert sum(row['positive_rays'].values())==counts
        row['pole_orders']={int(k):n for k,n in row['pole_orders'].items()}
        for D,h in zip((400,2000),expo):
            p=row['budgets'][str(D)]
            L=-F(p['left']);B=F(p['right'])
            assert p==budgets(cut,old[cut],row,int(L),D)
            assert p['exponent']==h and h+2<30000
            theta=F(p['theta'])
            assert theta==(B+BETA)/(B+L)
            a,b=theta.numerator,theta.denominator
            assert RAY[cut]**(b-a) * 2**(a*p['old_exponent'])<=D**b
            # Evaluate the actual product at a rigorous upper bound on
            # |(b+p-2B)/(b-p)| over |b|=beta, point by point.
            count=0;product=arb(1)
            for q,n in row['pole_orders'].items():
                for j in range(ceil(-L*q),floor(B*q)+1):
                    if gcd(j,q)!=1:continue
                    r=F(j,q)
                    assert -L<r<B
                    numerator=abs(2*B-r)+BETA
                    denominator=abs(abs(r)-BETA)
                    assert denominator
                    product*=ball(numerator/denominator)**n
                    count+=1
            assert product<arb(2)**p['blaschke']
            c=int((product.log()/arb(2).log()).upper().ceil().unique_fmpz())
            print(cut,D,count,'real poles; direct log2 cost',c,'<=',p['blaschke'])
    print('All six bounds pass.  For D=400 or 2000 the combined exponent is below 30000.')
if __name__=='__main__':
    with ctx.workprec(160):
        check()

