from pathlib import Path
import json,csv,sys
import mpmath as m
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import lo,nlo,eec,ps_gpl
from concurrent.futures import ProcessPoolExecutor
def evaluate_point(s):
    with m.workdps(66):
        v=eec.leading_nf(s,26)
        alt=ps_gpl.components(s,26)
        matrix_shift=max(abs(x-y) for x,y in zip(alt,v["ps"]))
        assert matrix_shift<m.mpf("1e-25")
        t=eec.leading_nf(s,36,extra=12)
        a,b,c=t['total']
        errA=abs(a-lo.stripped(s));errB=abs(b-nlo.nf(s))
        shift=abs(v['total'][2]-c)
        assert max(errA,errB,shift)<m.mpf('1e-25'), (s,errA,errB,shift)
        print(s,m.nstr(c,23),m.nstr(errB,3),m.nstr(shift,3),flush=True)
        row={"z":s,"matrix_check":m.nstr(matrix_shift,6),'Cff':m.nstr(c,35),'Cff_SU3_nf5':m.nstr(25*c/3,35),'A_error':m.nstr(errA,6),'B_error':m.nstr(errB,6),'C_precision_shift':m.nstr(shift,6)}
        for channel in ['pp','ps','ss']:
            for j,label in enumerate(['A','B','C']):row[label+'_'+channel]=m.nstr(t[channel][j],35)
        return row
def run():
    with ProcessPoolExecutor(3) as pool:
        rows=list(pool.map(evaluate_point,(ROOT/'data/nine_z.txt').read_text().split()))
    with (ROOT/'results/nf2.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    try:eec.C('.5')
    except NotImplementedError:pass
    else:raise AssertionError('missing term silently filled')
if __name__=='__main__':run()
