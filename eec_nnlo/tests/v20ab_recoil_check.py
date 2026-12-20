"""Compare the D=4 analytic angular finite part to the independent CDR subtraction."""
from pathlib import Path
import json
import numpy as np
from abrr_strip import integrate,residue
from v20ab_build import ROOT,bind
def check():
    rows=[]
    a=bind(True,True)
    for x,v,r,z in [(.45,.53,.88,.14),(.37,.84,.24,.44),(.42,.47,.62,.88)]:
        y=v*(1-x)/(1-z*x)
        ang=a([[x,y,z,r]])[0]
        for i in [0,1]:
            pp=np.array([[x,v,r,.5]])
            val=integrate([x,v,r],z,4,bool(i),72)
            R=residue(pp,z,4,bool(i))[0]
            d1=residue(pp,z,4+1j,bool(i))[0].imag
            d2=residue(pp,z,4+2j,bool(i))[0].imag
            dR=(8*d1-d2)/6
            aux=np.array([-ang[3*i+1]/r**2,ang[3*i]/r**2+2*(R+dR)])
            err=float(np.max(abs(val-aux)/(1+abs(val))))
            rows.append(dict(x_y_r_z=[x,y,r,z],PG=bool(i),old_cdr=val.tolist(),new=aux.tolist(),error=err))
    print(max(t['error'] for t in rows))
    assert max(t['error'] for t in rows)<1.e-8
    (ROOT/'results/v20ab_recoil_check.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':check()
