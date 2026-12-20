"""Regression test for assembled singlet, with truly disjoint cut contributions."""
from v20sing_total import *
from v20sing_gdirect import direct

def reference(s):
    x=read('v20srr_checks.json')['points']
    if s in x:return from_estimate(nonreal(s),x[s]['current'],'v20srr_checks.json:current')
    assert angle(s)==angle('3/4')
    from v20srr import estimate
    name='v20sing_rr_3_4.json'
    if not (RESULT/name).exists():
        row=estimate(.75,m=17,n=40,rep=8,seed=782915)
        (RESULT/name).write_text(json.dumps(row,indent=1,allow_nan=False)+chr(10),encoding='utf-8')
    return from_estimate(nonreal(s),read(name),name)

def run():
    existing=read('v20srr_checks.json')['points']
    output=dict(scope='S(z), kappa stripped. rr_sampling_se is only the scramble standard error for R_P. Finite F/B/GP errors are separate.',points={})
    for s in ['0.5','0.37','0.75']:
        h=angle(s)
        table=output['points'][s]=dict(levels=[])
        for level in (1,2,3):
            row=evaluate(s,level)
            assert row['S']==row['total']
            assert abs(row['SU3_nf5']*99-40*row['S'])<1.e-13
            table['levels'].append(row)
            print(s,level,row['S'],row['rr_sampling_se'],flush=True)
        high=reference(s)
        table['high']=high
        print(s,'high',high['S'],high['rr_sampling_se'],flush=True)
        if s in existing:
            prev=read('v20srr_level3_'+s.replace('.','')+'.json')
            print(s,'archive',prev.get('mean'),flush=True)
            if 'mean' in prev:
                assert abs(row['RR']-prev['mean']['total'])<1.e-11
        mixed=read('v20sing_box_'+archive_name(h)+'.json')['steps']
        check=next(r for r in mixed if r['kind']=='legendre')
        f4=next(r for r in read('v20sing_fseries_'+key(h)+'.json')['steps']if r['kind']=='legendre')
        gp4=direct(float(h),92).sum()
        table['cross_checks']=dict(F_Fejer_minus_Legendre=row['F']-f4['total'],
                  box_Fejer_minus_Legendre=row['Bqg']-check['sum'],GP_GPL_minus_Gauss92=row['GP']-gp4)
        for k,w in zip(table['cross_checks'],[3.e-6,1.e-8,2.e-7]):assert abs(table['cross_checks'][k])<w
    path=RESULT/'v20sing_total.json'
    path.write_text(json.dumps(output,indent=1,allow_nan=False)+'\n',encoding='utf-8')
if __name__=='__main__':run()
