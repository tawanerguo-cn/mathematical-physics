"""Combine the three all-mass H series with two versions of the real remainder."""
from pathlib import Path
from flint import ctx,arb
import json
ROOT=Path(__file__).resolve().parents[1]
P=ROOT/'results'
def read(k):return json.loads((P/(k+'.json')).read_text(encoding='utf-8'))
def by(name,z):return next(a for a in read('v20ab_'+name) if a['z']==z)

# Selected nonidentical coordinate charts, not an error certificate.
settings=[
 (.01,68,52,54,36,46),(.05,44,39,40,32,36),(.1,38,34,36,30,34),
 (.25,30,32,34,28,30),(.5,28,34,0,28,32),(.75,30,34,0,28,30),
 (.9,36,40,0,30,34),(.95,40,44,0,32,36),(.99,58,60,0,36,46)]
def recompute():
    import v20ab_hpstab,v20ab_hss,v20ab_hps,v20ab_hsuite
    v20ab_hpstab.batch([a[0] for a in settings])
    pp=read('v20ab_hpp') if (P/'v20ab_hpp.json').is_file() else []
    for z,s0,s1,sl,p0,p1 in settings:
        if not any(a['z']==z for a in pp):
            pp.append(v20ab_hsuite.compute(z))
            (P/'v20ab_hpp.json').write_text(json.dumps(pp,indent=2)+'\n',encoding='utf-8')
        v20ab_hss.table([z],[s0])
        v20ab_hss.table([z],[s1],alternate=True)
        if sl:v20ab_hss.table([z],[sl],alternate='lowz')
        if z==.5:v20ab_hss.table([z],[26],True,True)
        for n,quad,sq in [(p0,False,False),(p1,z==.5,z!=.5)]:
            f=P/f'v20ab_hps_{z}_{n}{"_q" if quad else "_sq" if sq else ""}.json'
            if not f.exists():
                row=v20ab_hps.run(z,n,quad=quad,squared=sq)
                f.write_text(json.dumps(row,indent=2)+'\n',encoding='utf-8')
def assemble():
    ref={float(r['z']):r for r in read('series3')['points']}
    primary={r['z']:r for r in read('primary_h')['points']}
    out=[]
    for z,s0,s1,sl,p0,p1 in settings:
        pp=by('hpp',z)
        assert pp['certified']
        pole=float(arb(pp['pole']));hpp=float(arb(pp['fp']))
        simple=read(f'v20ab_hps_{z}_{p0}')
        name=f'hps_{z}_{p1}'+('_q' if z==.5 else '_sq')
        mixed=read('v20ab_'+name)
        double,ps_pole,hps=mixed['coeffs']
        oldss=next(a for a in read('v20ab_hss') if a['z']==z and a['n']==s0)
        ssfile='hss_lowz' if sl else 'hss_q_mapped' if z==.5 else 'hss_mapped'
        ss=by(ssfile,z)
        hss=float(ss['sum'])
        assert len(ss['sectors'])==7 and len(mixed['charts'])==31
        residue=pole+ps_pole
        h0=float(ref[z]['H0'])*2/3
        H=hpp+hps+hss
        prior=by('join_L2_44q',z)
        new_base=prior['base']+H+prior['RR_SS']
        R=prior['R']
        other=by('transfer',z)
        R2=other['recomposed_R']
        val=new_base+R
        mc=primary[z]['PS'][0]
        s_local=hps-5*ps_pole/3
        pull=(s_local-mc['mean'][1])/mc['se'][1]
        old_H=prior['H']+prior['H_SS']
        row=dict(z=z,H_PP=hpp,H_PS=hps,H_SS=hss,H_sum=H,
           exact_pp_file='v20ab_hpp.json',mixed_file='v20ab_'+name+'.json',ss_file='v20ab_'+ssfile+'.json',
           H_PS_n=p1,H_SS_n=ss['n'],pole2=double,pole1=residue,expected_H0=h0,pole1_diff=residue-h0,
           mixed_other_n=p0,mixed_other_diff=hps-simple['coeffs'][-1],
           ss_other_n=s0,ss_other_diff=hss-float(oldss['sum']),ps_vs_v2_pull=pull,
           old_H=old_H,H_change=H-old_H,base=prior['base'],RR_SS=prior['RR_SS'],
           R=R,R_after_transfers=R2,FFf=val,FFf_after_transfers=new_base+R2,
           old_FFf=prior['full'])
        assert abs(val-prior['full']-row['H_change'])<1.e-9
        assert abs(residue-h0)/(1+abs(h0))<5.e-8
        print(z,H,row['pole1_diff'],row['mixed_other_diff'],row['ss_other_diff'],pull,val,new_base+R2)
        out.append(row)
    (P/'v20ab_hcomplete.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    return out
if __name__=='__main__':
    import sys
    if '--rebuild-missing' in sys.argv:recompute()
    with ctx.workdps(40):assemble()
