"""Finite-part check using integrals of each Q_{p-1} residue."""
from abss_series import data, Jet
import json,math
from pathlib import Path
from mpmath import mp
import sympy as sp
root=Path(__file__).resolve().parents[1]
def integral(N,kind='ss'):
    a=sp.Symbol('a')
    L=(2+a)*(1+a)
    c=(1-sp.zeta(2)*a**2+2*sp.zeta(3)*a**3)*(1+a)/(2+4*a)
    ren=((1-1/L)/(L-2)-c/((3+2*a)*a)).series(a,0,3).removeO().expand()
    v2=Jet(*[mp.mpf(str(ren.coeff(a,k).evalf(mp.dps))) for k in range(3)])
    S,T=mp.zero,mp.zero
    for n,v in data(N,kind):
        p=Jet(n,1);l=p*(p-1)
        f=v*(2*p-1)/3
        S+=(f*(v2 if n==2 else (1-1/l)/(l-2)))[2]
        T+=(f/l)[2]
        yield n,mp.matrix([S,T])

def report():
    mp.dps=52
    out={}
    table=json.loads((root/'results/abss_contact.json').read_text())['SS']
    for name,key in [('ss','radiative'),('tree','tree')]:
        out[name]={}
        ref=mp.matrix([mp.mpf(str(sp.sympify(table[key][k]).evalf(mp.dps))) for k in ['FP','z_moment']])
        prev=[]
        for n,v in integral(1024,name):
            prev=([v]+prev)[:9]
            if n in (32,128,512,1024):
                sm=sum((math.comb(8,k)*v for k,v in enumerate(prev)),mp.zeros(2,1))/256
                out[name][n]=dict(raw=list(map(str,v)),raw_difference=list(map(str,v-ref)),smoothed_difference=list(map(str,sm-ref)))
                print(name,n,mp.nstr(v-ref,4),mp.nstr(sm-ref,4))
        assert max(abs(w) for w in sm-ref)<mp.mpf('1e-14')
    (root/'results/abss_contact_checks.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':report()
