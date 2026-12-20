from v20sing_mixfast import *
import json,time
from fractions import Fraction
def getruns(precision):
    data=json.loads((ROOT/'results/v20sing_mixcheck.json').read_text())
    results=[]
    for row in data:
        t,q,z=(float(Fraction(row[k]))for k in ('t','q','z'))
        y=np.array([float(Fraction(e['y']))for e in row['angles']])
        pred=np.array([float(e['formula'].split()[0][1:])for e in row['angles']])
        v=t*t*q;e=(1-t)*(1-t*q);u=1-y-v+e
        l=z/(1-z);w=e/(u*y);r=np.sqrt(l*w/(1-w));B=r*(1-y)
        A=l*u*r/(r*r*(1-u)+l)
        calc=run(A,B,r,z,precision)[:,0]
        err=max(abs(calc-pred)/(1+abs(pred)))
        print(z,calc,err,flush=True)
        results.append(dict(z=z,error=err))
    return results
if __name__=='__main__':
    from v20sing_mix_project import cases
    from v20sing_mixsectors import check
    out=dict(beta=cases(),identities=check())
    for p in ('double','long'):
        out[p]=getruns(p)
        assert max(r['error']for r in out[p])<1e-10
    (ROOT/'results/v20sing_mix_rule.json').write_text(json.dumps(out,indent=1)+chr(10),encoding='utf-8')
