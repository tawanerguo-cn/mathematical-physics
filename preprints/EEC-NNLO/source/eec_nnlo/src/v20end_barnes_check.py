"""Independent numerical check of the unbalanced Barnes integral by a vertical contour."""
from pathlib import Path
from mpmath import mp
from v20end_barnes import e,sigma0
import numpy as np
import json
ROOT=Path(__file__).resolve().parents[1]

def contour(n):
    rows={k:[mp.mpf(0)]*3 for k in (2,3)}
    xg,wg=np.polynomial.legendre.leggauss(n)
    for l,r in ((0,1),(1,3),(3,10)):
        for x,w in zip(xg,wg):
            y=mp.mpf(l)+(r-l)*mp.mpf(1+x)/2
            z=mp.mpf('0.5')+1j*y
            weight=z*mp.gamma(z)**2*mp.gamma(z+2)*mp.gamma(2-z)*mp.gamma(-z)/mp.gamma(z+4)
            args=(z,z,z+2,2-z,z+4)
            psi=[mp.digamma(a) for a in args]
            tri=[mp.psi(1,a) for a in args]
            for k,row in rows.items():
                b=(-k,1-k,-k-1,-1,-3*k-1)
                sgn=(1,1,1,1,-1)
                u=sum(sign*d*p for sign,d,p in zip(sgn,b,psi))
                v=sum(sign*d*d*t for sign,d,t in zip(sgn,b,tri))
                for j,val in enumerate((1,u,(u**2+v)/2)):
                    row[j]+=mp.re(weight*val)*mp.mpf(w)*(r-l)/(2*mp.pi)
    return rows

def run():
    with mp.workdps(28):
        rows={}
        for n in (18,32):
            vals=contour(n)
            rows[n]={}
            for k,v in vals.items():
                want=[mp.mpf(str(sigma0(k).coeff(e,j).evalf(27))) for j in range(3)]
                err=[float(abs(a-b)) for a,b in zip(want,v)]
                rows[n][k]={'numerical':list(map(float,v)),'abs_error':err}
                print(n,k,err,flush=True)
                if n==32:assert max(err)<1e-11
        return rows

if __name__=='__main__':
    (ROOT/'results/v20end_barnes_check.json').write_text(json.dumps(run(),indent=2)+'\n',encoding='utf-8')
