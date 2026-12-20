"""Small off-midpoint checks of reconstructed raw RV and three flavour moments."""
import json
from fractions import Fraction
from v20vvrest import RES,COLORS,POWERS,assemble,saved,data,read,mp,fmt
import numpy as np

def singlet(z):
    if z=='0.75':
        return [{k:r[k]for k in ('level','Bqq','Bgg','Bqg','F','box')} for r in data('v20sing_total',z)['levels']]
    assert z=='0.25'
    from v20sing_total import box,fermion,controls
    h=Fraction(z)
    rows=[]
    for level in (1,2):
        B,_=box(h,controls(level),False)
        F,_=fermion(h,level,False)
        row=dict(level=level,**B,box=sum(B.values()),F=float(F['total']))
        print(z,'singlet',row,flush=True)
        rows.append(row)
    return rows

def run():
    mp.dps=42
    result=dict(colors=COLORS,powers=POWERS,
        scope='Off-midpoint open dz, b=-epsilon. Bare RV. First three colors use a single low-order H4 truncation (bulk 6^3 x 8 per chart). No error bound.',
        flavor='FFf and FAf use v20virt_fg side grids n=14. Fff uses v20hardff_raw H4. Alternatives are diagnostic and share local amplitudes.',
        singlet='At .25 direct Bqq=64 Bgg=116, Bqg=12,24 and two F levels. At .75 stored v20sing_total levels. No GP here.',
        points={})
    for z in ('0.25','0.75'):
        S=singlet(z)
        half=read('v20vvrest_mom_'+z+'_6_4')
        x=np.array(half['H4'])
        y=np.array(half['H4_plain'])
        coarse,fine=[np.array(read('v20virt_fg_'+z[2:]+'z_'+p)['H4'])for p in ('10_6','14_8')]
        target=mp.mpf(data('v20hardff_raw',z)['H4'])
        q=[*x[:3],*fine[:2],target,S[-1]['F']+S[-1]['box']]
        input_p=saved(z)
        rv=assemble(input_p,q)['RV']
        shifts=dict(unmodified_minus_corrected=(y-x).tolist(),flavor_fine_minus_coarse=(fine-coarse).tolist(),
            corrected_minus_selection=(x-np.array(q[:6],dtype=float)).tolist(),
            Fff_fine_minus_reference=float(fine[-1])-float(target),S_last_change=(S[-1]['F']-S[-2]['F'])+(S[-1]['box']-S[-2]['box']))
        out=dict(H4=[str(i)for i in q],RV=fmt(rv,20),H4_S_levels=S,diagnostics=shifts)
        result['points'][z]=out
        print(z,'RV_b0',fmt(rv[:,4],12),flush=True)
    (RES/'v20vvrest_sides.json').write_text(json.dumps(result,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':run()
