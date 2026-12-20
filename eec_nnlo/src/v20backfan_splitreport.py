"""Sum the split single-face integrals. Check the cubic rapidity poles to weight five."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20input import results,colors
from collections import defaultdict
import json
import sympy as s

def read(name):return json.loads((results/f'v20{name}.json').read_text(encoding='utf8'))

def sumsplit():
    Z=defaultdict(lambda:s.S.Zero)
    for tag in 'GCE':
        A=read('backfan_splitenergy_'+tag)
        D=read('backfan_splitpoles_'+tag)
        for k,rows in A.items():
            for c,j,v in rows:Z[int(k),c,j,0]+=s.sympify(v)
        for k,tab in D.items():
            for z,rows in tab.items():
                for c,j,v in rows:Z[int(k),c,j,int(z)]+=s.sympify(v)
    return Z
def check(Z):
    H=read('backrad')['coefficients'];b=s.Symbol('b')
    g=[s.S.One]
    for n in range(1,6):
        g.append(s.expand(sum((-1)**j*(2+(-2)**j-3**j)*s.zeta(j)*g[n-j]for j in range(2,n+1))/n))
    checks=[]
    for k in (3,2):
        for c in colors:
            val=s.sympify(H[c]['lp'if k==3 else 'nlp'])
            if k==2:val-=(5+5*b)*s.sympify(H[c]['lp'])
            val=s.series(val,b,0,6).removeO().expand()
            for n in range(6):
                r=s.expand(6*sum(g[n-j]*val.coeff(b,j)for j in range(n+1)))
                err=s.expand(Z[k,c,n-5,-3]-r)
                if err:print('mismatch',k,c,n,r,err,flush=True)
                checks.append((k,c,n,str(r),str(err)))
    return checks
def run():
    Z=sumsplit();checks=check(Z)
    nerr=sum(z[-1]!='0'for z in checks)
    print('checks',len(checks),'disagree',nerr,flush=True)
    out=dict(scope='RR, m=3, one frozen gap, two spectator legs on one side. Sum over both orientations before mirrored X_i corrections; not a physical coefficient.',
             weight='[product(v_i)/((1+V)(1+U)^2)]^eta, theta=eta/b. Prior to stripping z^(5+5b).',
             entries='order k (3=LP, 2=NLP), colour, b power, theta power, value',
             data=[[k,c,j,z,str(s.expand(v))]for (k,c,j,z),v in sorted(Z.items())if s.expand(v)],
             reference='independent quadruple residue in v20backrad.json times 6',
             checks=len(checks),disagreements=[z for z in checks if z[-1]!='0'])
    (results/'v20backfan_splitreport.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':run()
