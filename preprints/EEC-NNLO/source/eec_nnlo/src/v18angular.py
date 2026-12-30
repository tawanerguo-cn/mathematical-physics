from v18separate import *
import sympy as s
def exact():
    h=s.Symbol('h')
    tab=json.load(open(root/'results/v18two.json'))
    C=defaultdict(int)
    for c,k,i,j,P,w in tab:
        C[c]+=s.Rational(w)*(1-h)**k*prod(mult(h,l)for l in P)/mult(3*h,sum(P))
    Wt=[W(h,a,5-a,0 if a==1 else -1,-3 if a==1 else -2)for a in (1,2)]
    return {c:s.factor(v)for c,v in C.items()},[[s.factor(v)for v in t]for t in Wt]
def run():
    mp.dps=42
    T=json.load(open(root/'results/v18two.json'))
    C,w=exact();print(C,w,flush=True)
    out=[]
    for x in ['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99']:
        Z=mp.mpf(x);R=[]
        for n,r in [(20,'.019'),(28,'.012')]:
            points=[mp.mpf(r)*mp.expjpi(mp.mpf(2*k)/n)for k in range(n)]
            vals=[evalall(1+b,Z,T)for b in points]
            R.append({c:[mp.fsum(v[c]*b**i for v,b in zip(vals,points)).real/n for i in range(5,-1,-1)]for c in C})
        err=max(abs(a-b)/(1+abs(b))for c in C for a,b in zip(R[0][c],R[1][c]))
        print(x,mp.nstr(err,5),mp.nstr(R[1]['FFA'],6),flush=True)
        assert err<mp.mpf('1e-15')
        out.append(dict(z=x,values=R[1],scaled=err))
    (root/'results/v18angular.json').write_text(json.dumps(dict(scope='RR 2+3 cross pairs, b^-5 through b^0, Born',C=C,W=w,points=out),default=str,indent=1)+'\n')
if __name__=='__main__':run()
