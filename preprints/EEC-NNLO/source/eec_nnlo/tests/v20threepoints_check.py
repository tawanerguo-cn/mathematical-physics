"""Check exact color conventions, raw point sums, and the added singlet calculation."""
import argparse,csv,json
from pathlib import Path
from hashlib import sha256
import numpy as np
from v20threepoints import RES,ROOT,DEFAULT,Z,EM,NS,COLORS,point,evaluate,check,lower
from v20sing_gdirect import direct
from v20sing_total import assemble
from mpmath import mp
import endpoints

def run(np_file=DEFAULT):
    d=json.loads((RES/'v20threepoints.json').read_text(encoding='utf8'))
    assert Path(np_file).name==d['FFA_FAA_source']
    for f,h in d['hashes'].items():
        p=RES/(np_file if f==d['FFA_FAA_source']else f)
        assert sha256(p.read_bytes()).hexdigest()==h,f
    rows=list(csv.DictReader((RES/'v20threepoints.csv').read_text(encoding='utf8').splitlines()))
    assert len(rows)==6
    assert [float(z)for z in d['points']]==list(Z)
    for z in Z:
        a=d['points'][str(z)]
        u=point(z,np_file)
        for mode in ['Born','total']:
            r=a[mode]
            line=next(t for t in rows if float(t['z'])==z and t['normalization']==mode)
            assert u[mode]==r
            for c in COLORS:check(line[c],r['stripped'][c])
            for charge,tag,csvkey in [('0','non_singlet','SU3_nf5_NS'),('1/11','EM','SU3_nf5_EM')]:
                # Independent source of group factors, including the current trace.
                mapping=endpoints.color_subs(3,5,charge)
                F,A,f,S=[mapping[k]for k in (endpoints.CF,endpoints.CA,endpoints.F,endpoints.S)]
                weights=(F**3,F**2*A,F*A**2,F**2*f,F*A*f,F*f**2,S)
                val=sum(float(w)*r['stripped'][k]for k,w in zip(COLORS,weights))
                check(val,line[csvkey])
                check(val,evaluate(str(z),mode,charge,np_file))
                check(val,r[tag])
        for tag in ['non_singlet','EM']:
            check(a['Born'][tag]-a['total'][tag],a['lower']['Born_minus_total'])
        for k in ('AF','Fig1708_v7','Fig1708_flat','Fig1708_logit','Fig1603_if_Born','Fig1603_if_total'):
            r=a['references'][k]
            check(r['NS_minus_ref'],a['total']['non_singlet']-r['total'])
            check(r['EM_minus_ref'],a['Born']['EM']-r['Born'])
            check(r['EM_minus_ref']-r['NS_minus_ref'],a['Born']['weighted']['S'])
    # No reuse of the original all-cut table at the new angle.
    a=json.loads((RES/'v20threepoints_s.json').read_text(encoding='utf8'))
    for k,j in [('high','3'),('low','2')]:
        t=a['RR_'+k]
        x=np.array(t['per_seed'])
        s=x[:,:3].sum(axis=1)
        check(s.mean(),t['mean']['total'])
        check(s.std(ddof=1)/np.sqrt(len(x)),a[k]['rr_sampling_se'])
        check(assemble(a['nonreal_'+j],t['mean'])['S'],a[k]['S'])
    g=direct(.25,92)
    delta=a['high']['GP']-float(g.sum())
    assert abs(delta)<2e-7,delta
    old=next(t for t in csv.DictReader((RES/'singlet.csv').read_text(encoding='utf8').splitlines())if float(t['z'])==.25)
    x=dict(Files_checked=len(d['hashes']),color_products=12,finite_sums=6,
           singlet_GP_Gauss92=g.tolist(),singlet_GP_GPL_minus_Gauss92=delta,
           singlet_high_minus_low=a['high']['S']-a['low']['S'],
           singlet_high_minus_old_sharing_three=a['high']['S']-float(old['S']),old_SE=float(old['se']),
           singlet_RR_SE=a['high']['rr_sampling_se'],scope='Regression diagnostics, no global uncertainty bound.')
    (RES/'v20threepoints_check.json').write_text(json.dumps(x,indent=1)+'\n',encoding='utf8')
    print(x)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--np-file',default=DEFAULT)
    run(p.parse_args().np_file)
