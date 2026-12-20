"""Independent small-angle numerical check using the full spectral sum."""
import si3series as S
import json
from mpmath import mp
def run():
    S.compile()
    mp.dps=45
    c=json.loads((S.ROOT/'results/si3small.json').read_text())
    c2,c1=(mp.mpf(c['log'+str(k)]['decimal']) for k in (2,1))
    rows=[]
    for i in range(2,10):
        z='1e-'+str(i)
        l=mp.log(mp.mpf(z))
        a,b=[S.spectrum(z,k)[-1] for k in (20,30)]
        r=mp.mpf(b)-c2*l**2-c1*l
        print(z,a,b,mp.nstr(r,16),flush=True)
        rows.append(dict(z=z,N20=a,N30=b,remainder=str(r)))
    (S.ROOT/'results/si3smallcheck.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':run()
