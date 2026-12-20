"""Specialize the rational PS coefficients at a requested angle, without numerical quadrature."""
from fractions import Fraction
from v20ab_hpsfan import *
def destination(x):
    zval=Fraction(str(x))
    p,q=zval.numerator,zval.denominator
    if not 0<p<q:raise ValueError
    root=ROOT/f'build/v20ab_hps_{p}_{q}'
    root.mkdir(exist_ok=True,parents=True)
    return p,q,root

def save(i,n,D,c,locations):
    for p,q,root in locations:
        path=root/f'p{i}.json'
        if path.exists():continue
        degree=int(n.degrees()[-1])
        coef={}
        for (j,k,l,h),v in n.terms():
            idx=(int(j),int(k),int(l),0)
            coef[idx]=coef.get(idx,0)+int(v)*p**int(h)*q**(degree-int(h))
        f=R.from_dict(coef)
        out=[]
        for b in bitslist:
            h=shifted(f,b)
            terms=[[int(x),int(y),int(s),int(a)] for (x,y,s,_),a in h.terms()]
            out.append(terms)
        path.write_text(json.dumps(dict(degree=degree,scale=c*q**degree,den=D,polys=out),separators=(',',':')),encoding='utf-8')
def batch(xs):
    locations=[destination(x) for x in xs]
    src=json.loads((ROOT/'data/v20ab_hpspol.json').read_text(encoding='utf-8'))
    for i in range(8):
        if all((d/f'p{i}.json').exists() for _,_,d in locations):continue
        check_denominator(i,src[i][1])
        save(i,*strip(i,src[i][0]),locations)
    return locations

def table(x):return batch([x])[0][-1]
if __name__=='__main__':
    import sys
    batch(sys.argv[1:] or ['.5'])
