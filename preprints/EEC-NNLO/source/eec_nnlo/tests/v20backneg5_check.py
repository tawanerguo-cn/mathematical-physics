"""Third-path, Gauss-contiguity and data-coverage checks for the 5-line rows."""
from v20backneg5_period import *
from mpmath import mp
from hashlib import sha256
from v20backneg_join import sum_rows,add

def exactpath(e=3):
    if not (results/f'v20backneg5_last{e}.jsonl.gz').exists():prepare(e)
    T=contract(e)
    H={}
    for a in (5,-5):
        doc=json.loads((results/f'v20backneg5_2B{a}.json').read_text(encoding='utf8'))
        H[a]={(i,j,d):s.sympify(x)for i,j,d,x in doc['rows']}
    for k in set(T)|set(H[5])|set(H[-5]):
        pred=sum(s.Rational(e+a,2*e)*H[a].get(k,0)for a in (5,-5))
        assert s.expand(T.get(k,0)-pred)==0,(k,T.get(k,0),pred)
    return len(T)
def angular():
    mp.dps=65
    def val(R,beta):
        def poly(p):
            return sum(mp.mpf(int(x.numerator))/int(x.denominator)*beta**n for n,x in enumerate(p.coeffs()))
        return poly(R.u)/poly(R.v)
    tests=[]
    cases=set()
    for tag,d,col,(a,p,r,z,f),l,ex,q in rows(2,'B'):
        if p>z:a,f=f,a
        cases.add((a,f,l))
    for g in ('.19','.62','.91'):
        theta=mp.mpf(g)
        b0=mp.mpf('.127');u=1-theta
        K=-b0*theta/(1-b0)*mp.hyp2f1(1,1,2-b0,theta)
        for a,f,l in sorted(cases):
            L=l-b0
            result=mp.gamma(f)*mp.gamma(L-f)*u**(a+f-L)*sum(
                val(x,-b0)*theta**e*u**h*(K if i else 1)
                for (i,e,h),x in euler(0,a-1,l-a-1,-f).items())
            original=mp.gamma(L)*mp.beta(L-a,a)*mp.beta(L-f,f)*mp.hyp2f1(L-a,L-f,L,theta)
            tests.append(float(abs(result-original)/(1+abs(original))))
    assert max(tests)<1.e-53,max(tests)
    return dict(cases=len(cases),comparisons=len(tests),scaled_max=max(tests),dps=mp.dps)
def run():
    install(845)
    T={}
    for u in (1,2):
        h=json.loads((results/f'v20backneg5_{u}.json').read_text(encoding='utf8'))
        n=sum(q for k,q in h['count'])
        assert n==sum(1 for _ in rows(u))
        assert not add(sum_rows([f'_beta{u}',f'_box{u}',f'5_{u}'],1),sum_rows(['_beta3'],0),-3+u)
        T[u]=n
    out=dict(input_rows=T,angular=angular(),complete_q_minus_1=True,third_direction_matches=exactpath())
    print(out,flush=True)
    (results/'v20backneg5_check.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':run()

