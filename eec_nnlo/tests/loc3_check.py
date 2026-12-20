"""Direct references and endpoint checks. All results refer only to this local block."""
from loc3 import combined,ROOT,evaluate,endpoint,bernstein,moment,gpls,_direct,mp,json
import csv,sympy as s
from pathlib import Path
from loc3_end import L,check as check_conn
def read(f):return json.loads((ROOT/'results'/f).read_text())
def saved(name,x):
    (ROOT/'results'/name).write_text(json.dumps(x,default=str,indent=2)+'\n')
def check_points():
    out={}
    mp.dps=37
    for z,d in read('primary_match.json')['points'].items():
        a=evaluate(z)
        v=out[z]=dict(gpl=a,direct={k:d[k] for k in a if k in d},abs_error={})
        for key,y in d.items():
            if key not in a:continue
            if isinstance(y,list):err=max(abs(x-mp.mpf(b)) for x,b in zip(a[key],y))
            else:err=abs(a[key]-mp.mpf(y))
            v['abs_error'][key]=err
        merged=combined(z)
        v['combined_error']=max(abs(a[k]-b) for k,b in merged.items())
        assert v['combined_error']<mp.mpf('1e-31')
        print(z,mp.nstr(a['D3'],16),mp.nstr(a['F0'],16),mp.nstr(max(v['abs_error'].values()),4),flush=True)
    saved('loc3_points.json',out)
    assert max(err for d in out.values() for err in d['abs_error'].values())<mp.mpf('1e-9')

def check_end():
    out={}
    mp.dps=38
    for side in [0,1]:
        d='1e-10'
        z='0.9999999999' if side else d
        a=evaluate(z)
        with mp.workdps(53):b=evaluate(z)
        a.pop('soft_mass_poly')
        v=out[side]=dict(d=d,scaled_errors={})
        for k in a:
            vals=endpoint(k,side)
            diff=abs((a[k]-b[k])/max(1,abs(b[k])))
            l=s.log(s.Rational(d))
            y=sum(s.Rational(d)**j*p.subs(L,l) for j,p in vals.items())
            approx=mp.mpf(str(y.evalf(43)))
            asym=abs((approx-a[k])/max(1,abs(a[k])))
            v['scaled_errors'][k]=[diff,asym]
        err=max(max(t) for t in v['scaled_errors'].values())
        print('endpoint',side,mp.nstr(err,4),flush=True)
        assert err<mp.mpf('1e-33')
    saved('loc3_endpoint_checks.json',out)
def check_mom():
    mp.dps=50
    out={}
    def data(f):return list(csv.DictReader((ROOT/'results'/f).open()))
    old=data('EEC_CF2Tnf_moments.csv')
    probes=data('EEC_CF2Tnf_probes.csv')
    beta=read('primary_beta_cov.json')['inputs']
    for name,n,fun in [('power',3,moment),('Bernstein8x9',9,bernstein)]:
        out[name]=[]
        for k in range(n):
            D,F=(mp.mpf(str(fun(ch,k).evalf(54))) for ch in ('D3','F0'))
            d,f=(mp.mpf(old[k][ch] if n==3 else beta[ch][k]) for ch in ('D3','F0'))
            old_y=mp.mpf(old[k]['CF2Tnf_estimate'] if n==3 else probes[k]['CF2Tnf_probe'])
            shift=(D-d)-(mp.mpf(10)/9+6)*(F-f)
            out[name].append(dict(k=k,D3=D,F0=F,prior_D3=d,prior_F0=f,controlled_mean_shift=shift,
                     prior_estimate=old_y,revised_estimate=old_y+shift))
        print(name,'max shift',mp.nstr(max(abs(r['controlled_mean_shift']) for r in out[name]),6),flush=True)
    assert max(abs(r['controlled_mean_shift']) for r in out['power'])<mp.mpf('5e-5')
    assert max(abs(r['controlled_mean_shift']) for r in out['Bernstein8x9'])<mp.mpf('.1')
    ref=read('primary_match_moment.json')
    out['catani_0']={}
    for k in ('E20','E11'):
        r=-48*mp.mpf(ref['catani'][k]['precise'])
        d=mp.mpf(str(moment(k).evalf(54)))
        out['catani_0'][k]=dict(exact=d,independent=r,abs_diff=abs(d-r))
        assert abs(d-r)<mp.mpf('1e-31')
    saved('loc3_moment_checks.json',out)
if __name__=='__main__':
    check_mom()
    check_conn()
    check_points()
    check_end()
