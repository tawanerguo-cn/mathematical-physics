"""Complex Cauchy check of the unexpanded ordered two-soft projection."""
from v20mixsoft import ROOT,mp,json,exact
from v20mixO import solveO,J
from scipy.special import roots_legendre
def ordered(nu,rule):
    c=mp.exp(-mp.euler)
    g=lambda a:mp.exp(mp.euler*nu*a)*mp.gamma(1+nu*a)
    a=nu/2
    # Subtract only the two powers at the common lower endpoint s=0.
    A=4*g(.5)*g(1.5)/3
    B=g(2)*g(-1.5)*g(1)*g(.5)/(6*g(1.5)*g(-1)*g(-.5))
    acc=A*2*mp.gammainc(a,0,c)*a*c**(-a)+B*mp.gammainc(2*nu,0,c)*nu*c**(-2*nu)
    acc-=A*2+4*B/2
    def ai(s):return nu**2*exact(nu,.5,1,.5,s,1)
    def ab(s):return nu**2*exact(nu,.5,.5,1,s,1)
    for t,w in rule:
        p=t**a
        L=mp.exp(-c*t)*(ai(t)-A-B*p**3)-(1+t)**(-2*nu)*ab(t)+A+4*B*p**3
        R=mp.exp(-c/t)*ai(1/t)
        acc+=nu*w/t*(p*L+R/p)
    return 2*g(2)*acc
def check(n=24,k=14):
    x,w=roots_legendre(n)
    rule=[(y,2*t**3*mp.mpf(v))for u,v in zip(x,w)for t in [(mp.mpf(u)+1)/2]for y in [t**4]]
    vals=[]
    for i in range(k//2+1):
        b=mp.mpf('.02')*mp.expjpi(mp.mpf(2*i)/k)
        vals.append((b,ordered(b,rule),1 if i in [0,k//2]else 2))
    pred=[mp.fsum(m*mp.re(v/b**j)for b,v,m in vals)/k for j in range(5)]
    j0=json.loads((ROOT/'results/v20mixO.json').read_text())['J']
    known=[mp.mpf(str(v.subs({J:j0}).evalf(36)))for v in solveO()]
    return dict(n=n,k=k,recovered=list(map(float,pred)),difference=[float(a-b)for a,b in zip(pred,known)])
if __name__=='__main__':
    with mp.workdps(36):
        out=[]
        for n in [22,36,60]:
            r=check(n)
            print(r,flush=True)
            out.append(r)
        assert max(map(abs,out[-1]['difference']))<1e-6
        (ROOT/'results/v20mix_ordered.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
