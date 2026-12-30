"""Independent exact-parameter finite-difference check of the cubic PP HPL coefficient."""
import json
import mpmath as mp
from v4f_pp import smooth,seed
from v4f_weight4 import smooth_coefficients
from v4f_run import RES,GRID

def verify(dps=58):
    with mp.workdps(dps):
        shift=mp.mpf('1e-9')
        values={j:seed(2,shift*j,True) for j in [-2,-1,1,2]}
        out={}
        for label in GRID:
            x=mp.mpf(label)
            N=int(mp.ceil((dps+8)*mp.log(10)/(-mp.log(x))))
            v={j:smooth(x,2,shift*j,N,True,m) for j,m in values.items()}
            deriv=(v[2]-2*v[1]+2*v[-1]-v[-2])/(12*shift**3)
            row=smooth_coefficients(label)
            out[label]={'coefficients':list(map(str,row)),
                        'order_3_from_full_3F2':str(deriv),
                        'relative_shift':str(abs(deriv-row[3])/(1+abs(row[3])))}
            print(label,mp.nstr(row[3],19),mp.nstr(mp.mpf(out[label]['relative_shift']),5),flush=True)
        return {'dps':dps,'step':str(shift),'method':'centered third derivative / 3! on exact eps-dependent smooth with 3F2(1); O(step^2) truncation. Not bounds.',
                'points':out}
if __name__=='__main__':
    (RES/'v4f_weight4_check.json').write_text(json.dumps(verify(),indent=2)+'\n')
