"""Assemble first C moment from independently sampled RV and RR replicates."""
from pathlib import Path
import json,gzip,csv,sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
LOG=ROOT/'data/v5c_scan.json.gz'
TASKS={'rv':'4_extended_15_24850','rv64':'4_double_15_24850',
       'rr':'15_double_18_26550','rr_cs':'5_double_18_25850','rr_ld':'15_extended_17_27550'}

def summarize(raw):
    def stat(y):
        return dict(value=float(y.mean()),se=float(y.std(ddof=1)/np.sqrt(len(y))))
    def values(tag,cut):
        rows=raw[tag]
        k=rows[0]['cut'].index(cut)
        return np.array([row['mean'][k] for row in rows]).T
    tests={}
    for name,rows in raw.items():
        tests[name]=dict(samples=len(rows)*2**rows[0]['power'],replicates=len(rows),
                         volume=stat(np.array([t['phase'] for t in rows])),
                         max_single_point_over_replica={str(c):max(t['peak'][i][2] for t in rows)
                            for i,c in enumerate(rows[0]['cut'])})
    with (ROOT/'results/reference_vv_moments.csv').open() as f:
        tab=list(csv.DictReader(f))
    vv,=[float(x['C']) for x in tab if x['precision']=='orig' and int(x['k'])==0 and float(x['y0'])==0]
    dual=json.loads((ROOT/'results/v5c_dual.json').read_text())
    out=[]
    for cut in raw['rv'][0]['cut']:
        rv,rr=values('rv',cut),values('rr',cut)
        v0=values('rv64',cut)[2]
        rv_err=stat(rv[2]);rr_err=stat(rr[2])
        total=vv+rv_err['value']+rr_err['value']
        se=np.hypot(rv_err['se'],rr_err['se'])
        old_rv=stat(rv[0]+rv[3])
        j=dual['cuts'].index(cut)
        old_rv['value']+=dual['mean'][j]
        old_rv['se']=float(np.hypot(old_rv['se'],dual['error'][j]))
        out.append(dict(cut=cut,rv=rv_err,rv_g=stat(rv[0]),rv_q=stat(rv[1]),
                        rr=rr_err,rr_g=stat(rr[0]),rr_q=stat(rr[1]),
                        rv_double_minus_extended=stat(v0-rv[2]),
                        rr_cs=stat(values('rr_cs',cut)[2]),
                        rr_extended=stat(values('rr_ld',cut)[2]),
                        tree_shift=dual['mean'][j],extra_loop_shift=stat(rv[3]-rv[1]),
                        rv_original_reconstructed=old_rv,layer_C_I0=total,layer_C_se=float(se),
                        FFF_I0=8*total,FFF_se=float(8*se),
                        SU3_Cpar=total*8/9,SU3_Cpar_se=float(se*8/9)))
    return dict(definition='2 z (1-z) moment, C=N^-2 layer after stripping (N-1/N). No extrapolation.',
                uncertainties='replicate SE only; finite all-pairs cutoff on four and five body samples',
                vv=vv,checks=tests,scan=out)
def archive():
    raw={}
    for tag,name in TASKS.items():
        rows=[]
        for line in (ROOT/'build/v5c'/f'{name}.jsonl').read_text().splitlines():
            row=json.loads(line)
            del row['seconds']
            rows.append(row)
        raw[tag]=rows
    assert [len(raw[tag]) for tag in TASKS]==[16,16,24,16,8]
    LOG.write_bytes(gzip.compress(json.dumps(raw,separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':
    if '--archive' in sys.argv:archive()
    raw=json.loads(gzip.decompress(LOG.read_bytes()))
    report=summarize(raw)
    (ROOT/'results/v5c_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    for row in report['scan']:
        print(row['cut'],row['rv'],row['rr'],row['SU3_Cpar'],row['SU3_Cpar_se'],row['rv_original_reconstructed'])
