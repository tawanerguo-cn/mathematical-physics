"""Real polylogarithmic solution of the longitudinal primary-secondary channel.
Returns (A_Pg, L_PS) in Born normalization, a=alpha_s/(2*pi).
L_PS contains the finite plus-prescribed du/u integral with coefficient 1
and no finite term supported at u=0. See derivations/longps.md.
"""
from pathlib import Path
import json
from mpmath import mp

ROOT=Path(__file__).resolve().parents[1]
DATA=json.loads((ROOT/'results/longps_classical.json').read_text())
def components(z,digits=24,extra=0):
    """Pass decimal strings close to z=1. Returns a pair of mpmath real values."""
    if digits<2 or extra<0: raise ValueError('digits>=2, extra>=0 required')
    txt=None if hasattr(z,'_mpf_') else str(z)
    with mp.workdps(max(mp.dps, digits+extra+15, len(txt or '')+10)):
        v=mp.mpf(z if txt is None else txt)
        if not (0<v<1): raise ValueError('expected 0 < z < 1')
        guard=int(mp.ceil(-6*mp.log10(v)-2*mp.log10(1-v)))
        with mp.extradps(guard):
            v=mp.mpf(z if txt is None else txt)
            h=1-v
            basis=[mp.log(v),mp.log1p(-v),mp.zeta(2),mp.zeta(3),mp.polylog(2,v),mp.polylog(3,v),mp.polylog(3,h)]
            def evalrow(row):
                values=[]
                for exponents,num,D,a,b in row:
                    term=mp.polyval(num,v)/(D*v**a*h**b)
                    for f,n in zip(basis,exponents):
                        if n:term*=f**n
                    values.append(term)
                return mp.fsum(values)
            return tuple(evalrow(DATA[key]['poly']) for key in ('A_Pg','L_PS'))

def longitudinal(z,digits=24,extra=0):
    """Coefficient multiplying CF^2 TF nf, without massless contact."""
    return components(z,digits,extra)[1]

if __name__=='__main__':
    import sys
    for z in sys.argv[1:] or (ROOT/'data/nine_z.txt').read_text().split():
        print(z,*[mp.nstr(v,32) for v in components(z,digits=35)])
