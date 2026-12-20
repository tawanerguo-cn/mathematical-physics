"""Reproducible assembly of matched H4. No angular interpolation or H5 input."""
from pathlib import Path
from math import fsum,pi
import json
import numpy as np
P=Path(__file__).resolve().parents[1]/'results'
COLS=('FFF','FFA','FAA','FFf','FAf','Fff','S')
W=np.array([64/27,16/3,12,40/9,10,25/3,40/99])
def read(name):return json.loads((P/f'{name}.json').read_text(encoding='utf8'))
def total(cells):return np.sum([x['total'] for x in cells],axis=0)
def grouped(cells):
    return np.array([total([x for x in cells if x['key'][0]==s and (x['key'][1]==-1)==(j==-1)])
                     for s,j in ((0,-1),(0,5),(1,5),(2,5))])
def convert(vec):return dict(zip(COLS,map(float,vec)))

def profile(name,table,debit,ff):
    d=read('v20cm4_body_'+name)
    assert tuple(d['columns'])==COLS[:6]
    cells=d['cells']; keys=[r['key'] for r in cells]
    assert len(cells) in (8,32) and len(set(map(tuple,keys)))==len(cells)
    assert np.max(abs(total(cells)-d['total']))<1.e-8
    assert [r['key']for r in table['cells']]==keys
    correction=None
    if (P/f'v20cm4_arb_{name}.json').exists():
        correction=read('v20cm4_arb_'+name)
        assert [list(r['key'])for r in correction['cells']]==keys and 'total'in correction
        for r,t in zip(cells,correction['cells'],strict=True):
            if not t['replacements']:continue
            r['total']=np.array(r['total'])+t['delta']
            for k,q in enumerate(r.get('low',[])):
                q['sum']=np.array(q['sum'])+t['low_delta'][k]
                q['absolute']=np.array(q['absolute'])+t['low_abs_delta'][k]
        assert np.max(abs(total(cells)-correction['total']))<1.e-8
    elif name.endswith('log'):
        raise ValueError('Extreme cells require the v20cm4_arb correction')
    active=total(cells)+total(table['cells'])
    V=active-debit
    strata=grouped(cells)+grouped(table['cells'])
    assert np.max(abs(strata.sum(0)-active))<5.e-9
    checks=[r for c in cells for r in c['audit']]
    rec=dict(source='v20cm4_body_'+name+'.json',n=d['n'],m=d['m'],map=d['exps'],
        charts=len(cells),raw=active.tolist(),H4=V.tolist(),Fff_deviation=float(V[-1]-ff),
        groups_before_debit=strata.tolist(),hard_calls=d['hard'],mixed=d['mixed'],quad=d['quad'],
        repaired=d['repair'],quad_samples=sum(r['n']for r in checks),
        sum_abs_audit=np.sum([r['sumabs']for r in checks],axis=0).tolist(),
        volume_residual=d['volume']-1/12,
        peak_angular_group_before_arb=np.max([t['peak']for t in cells],axis=0).tolist())
    if correction:
        rec.update(arb_source='v20cm4_arb_'+name+'.json',
                   arb_rechecks=sum(t['replacements']for t in correction['cells']),
                   arb_correction=correction['delta'],arb_control_sum_abs=correction['check'])
    if 'low'in cells[0]:
        rec['unit_C_residual']=fsum(c['unit_C']for c in cells)-(119/12-pi*pi)
        rec['low_node_abs_by_axis']=np.sum([[q['absolute']for q in c['low']]for c in cells],0).tolist()
        rec['low_node_signed_by_axis']=np.sum([[q['sum']for q in c['low']]for c in cells],0).tolist()
    return rec

def singlet():
    su=[q for q in read('v20cms_hsmooth')if q['smooth']==[2]and q['split']==1]
    lo,hi=(next(q for q in su if q['orders']==[n]*5)for n in [10,12])
    check=next(q for q in read('v20cms_h4pilot')if q['orient']==2 and q['orders']==[10]*5)
    for s in (hi,lo,check):
        for lab,suf in [('GP',''),('GQ','global')]:
            assert abs(s['H4'+suf]-fsum(s[k]for k in ['B','F',lab]))<1.e-13
    return dict(local=hi['H4'],global_control=hi['H4global'],
              H4_global_minus_local=hi['GQ']-hi['GP'],
              H5_global_minus_local=hi['GP']-hi['GQ'],
              previous=lo['H4'],alternate=check['H4'],selected=hi,
              spread=fsum(abs(hi[q]-lo[q])for q in ['B','F','GP']))

def pack(primary='5_3_log',previous='4_2_log',compare='6_4_fuselog'):
    ff=read('v20hardff_moments')['Fff']['C']
    f=float(ff['H4_decimal'])
    S=singlet()
    D=read('v20virt_moment')['moments']['C']
    debit=np.array([float(x.split()[0].lstrip('['))for x in D['sum']])
    poles=read('v20cm4_poles')
    newest=poles['contours'][-1]; older=poles['contours'][-2]
    def reduce(q):return dict(cells=[dict(key=k['key'],total=v[-1])for k,v in zip(
                    read('v20cm4_face_22_9')['cells'],q['cells'],strict=True)])
    split=read('v20cm4_split') if (P/'v20cm4_split.json').exists() else []
    if len(split)<3:split=[]
    faces={32:reduce(newest),8:(split[-1]if split else read('v20cm4_face_24_10_fuse'))}
    before={32:reduce(older),8:(split[-2]if split else read('v20cm4_face_18_8_fuse'))}
    drift={n:np.sum([abs(np.array(x['total'])-y['total'])for x,y in
        zip(faces[n]['cells'],before[n]['cells'],strict=True)],axis=0)for n in faces}
    runs={}
    names=list(dict.fromkeys(('3_2','4_3','4_3_fuse','5_3_fuse','4_2_log','5_3_fuselog',primary,previous,compare)))
    for name in names:
        n=8 if 'fuse'in name else 32
        runs[name]=profile(name,faces[n],debit,f)
    selected=runs[primary]
    groups=np.array(selected['groups_before_debit'])
    prev=runs[previous]
    ref=runs[compare]
    def change(r):return abs(groups-r['groups_before_debit']).sum(axis=0)
    base=drift[selected['charts']]
    var=change(prev)+base
    cross=change(ref)+base+drift[ref['charts']]
    unc=np.maximum(var,cross)
    U=np.array([*selected['H4'][:5],f,S['local']])
    V=np.array([*unc[:5],0,S['spread']])
    aggregate={'H4':float(U@W),'triangle_diagnostic':float(V@abs(W)),'weights':W.tolist()}
    def shifted(a):
        du=np.array(a['H4'][:5])-U[:5]
        return {'net':du.tolist(),'SU3_nf5':float(W[:5]@du)}
    aggregate['previous_shift']=shifted(prev)
    aggregate['alternative_shift']=shifted(ref)
    return dict(normalization='Born, (alpha_s(Q)/(2*pi))^3, 6*integral z(1-z)H4 dz. F=CF, A=CA, f=TF*n_f, S=kappa.',
       columns=list(COLS),H4=convert(U),diagnostic=convert(V),primary=primary,previous=previous,cross=compare,
       SU3_nf5=aggregate,debit=D,Fff=ff,S=S,runs=runs,
       grouped_order=['01|23, b<q','01|23, q<b','02|13 shortest','03|12 shortest'],
       last_change=var.tolist(),alternative_change=cross.tolist(),
       face_orders={'32':[older['orders'],newest['orders']],'8':([q['orders']for q in split[-2:]]if split else [[18,8],[24,10]])},
       split_tangential_faces=bool(split),
       face_drift={str(k):x.tolist()for k,x in drift.items()},
       max_abs_R4_pole_residual=np.max(abs(np.array(newest['delta_poles'])),axis=1).tolist(),
       note='The first five entries use matched K with all normal terms, minus the common R4 debit. H3 and H5 excluded. S uses GP with local H5=RP. Do not add H4 to the complete FFf result from v20ab_angles. The last two runs and the alternative charts provide grid diagnostics only. No rigorous uncertainty except the separate exact Fff formula.')
def publish(*args):
    v=pack(*args)
    name=P/'v20cm4.json'
    out=name.with_suffix('.new')
    out.write_text(json.dumps(v,indent=1,allow_nan=False)+'\n',encoding='utf8')
    out.replace(name)
    print(v['H4'],v['diagnostic'],v['SU3_nf5'])
    return v

if __name__=='__main__':
    import sys
    publish(*sys.argv[1:])

