"""Recheck the most slowly converging node and the scalar kernel near boundaries."""
import si3series as S
import si3spectrum as G
from mpmath import mp
from si3cut import old
import json,subprocess
from pathlib import Path
def check():
    G.compile()
    S.compile()
    mp.dps=75
    oldseries=json.loads((S.ROOT/'results/si3series.json').read_text())
    z=oldseries['rows'][-1]['z']
    tail={oldseries['nodes'][-1]:oldseries['rows'][-1]['values'][-1][-1]}
    for n in (104,126):
        tail[n]=S.spectrum(z,n)[-1]
        print('N',n,'z',z,tail[n],flush=True)
    rows=[]
    for z,a,b in [('.01','.00001','.99999'),('.5','.01','.01'),('.99','.8','.54'),('.99','.001','.0002'),('.8','.5','.3')]:
        p=subprocess.check_output([str(S.binary),str(S.input_table)],input=f'{z} 0 {a} {b}\n',text=True).split()
        pairerrs=[str(abs(mp.mpf(w)-mp.mpf(v))/(1+abs(mp.mpf(v)))) for w,v in zip(p[0::2],p[1::2])]
        rows.append(dict(z=z,a=a,b=b,weighted_cell_errors=pairerrs))
        print(z,a,b,pairerrs)
    out=dict(z_tail=oldseries['rows'][-1]['z'],tail=tail,point_checks=rows)
    (S.ROOT/'results/si3tail.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':check()
