"""Combine the seven channels of the midpoint bare RV. Keep the grid history.

A reverse-matched total covers all 1667 kernel rows once. The graph table is
used for an audit and a difference only. Do not add that table to the total.
"""
from collections import Counter
from hashlib import sha256
from itertools import combinations
from mpmath import mp
import numpy as np
import json
from v20vvrest import COLORS,POWERS,saved,assemble,fmt,RES,numeric,data,read

def signature(keys):
    pairs=sorted([s,i,j,k]for s,i in keys for j,k in combinations(range(4),2))
    return dict(rows=len(keys),pairs=len(pairs),
        pair_sha256=sha256(json.dumps(pairs,separators=(',',':')).encode()).hexdigest())

def partition():
    from v19rv import valid
    from v20vvbulk import connected
    doc=read('v20vvbulk_partition')['rows']
    all_rows={(s,i):c for g in doc.values()for s,i,c,k in g}
    assert len(all_rows)==sum(map(len,doc.values()))==1667
    iso={(s,i):c for s,i,c,*rest in valid()}
    rest={(s,i):c for s,i,c,*rest in connected()}
    assert len(iso)==304 and not iso.keys()&rest.keys() and iso|rest==all_rows
    assert {(s,i):c for s,i,c,k in doc['isolated']}==iso
    basic={(s,i) for q in ('single','two')for s,i,c,k in doc[q]}
    extra={(s,i) for s,i,c,k in read('v20vvbulk_partial_983')['additional_rows']}
    assert len(basic)==641 and len(extra)==38 and not basic&extra
    resolved=set(iso)|basic|extra
    missing=set(rest)-resolved
    assert len(resolved)==983 and len(missing)==684 and not (set(iso)&missing)
    bycolor=Counter(all_rows[i]for i in missing)
    assert bycolor==read('v20vvbulk_partial_983')['remaining_rows_by_color']
    assert not bycolor['FFf']and not bycolor['Fff']
    assert sum(s=='RVs'for s,i in missing)==36 and bycolor['S']==48
    old=read('v20rv_wanswer')['all_1plus3']
    gaps={}
    for z,row in read('v20vvbulk_partial')['points'].items():
        combined=numeric([old[z][c]for c in COLORS[:6]])
        combined[:,2:]+=numeric(row['connected_641'])
        gap=max(abs(combined-numeric(row['partial_945'])).flat)
        assert gap<mp.mpf('1e-9')
        gaps[z]=fmt(gap,9)
    return dict(pair_serialization='sorted list of [source,row,i,j], i<j, zero-based, compact JSON UTF-8',
        all=signature(all_rows),isolated_v20rv_wide=signature(iso),resolved_connected=signature(basic|extra),
        resolved=signature(resolved),remaining=signature(missing),remaining_rows_by_color=dict(bycolor),
        residual_945_minus_641_minus_1plus3_abs=gaps)

def asarray(t):return np.asarray([mp.mpf(str(x))for x in t],dtype=object)
def source_grid():
    t=read('v20virt_psummary')
    assert t['colors']==list(COLORS[:6]) and float(t['z'])==0.5
    grids=[dict(file=q['source'],n=q['n'],m=q['m'],H4=q['H4'],without_edge_refinement=q['original'])
           for q in t['runs']]
    assert len(grids)>=2 and grids[-1]['H4']==t['H4']
    return grids

def input_colors(z='0.5',pg_files=None):
    assert mp.mpf(z)==mp.mpf('.5')
    runs=source_grid()
    if pg_files is not None:
        lookup={r['file']:r for r in runs}
        runs=[lookup[f] for f in pg_files]
    if not runs:raise ValueError('need guarded v20virt_psummary results')
    pure=asarray(runs[-1]['H4'][:3])
    vari=None if len(runs)<2 else fmt(pure-asarray(runs[-2]['H4'][:3]),11)
    flavor=read('v20virt_faf')
    assert flavor['colors']==list(COLORS[3:6]) and float(flavor['z'])==0.5
    alt=asarray(flavor['H4'])
    top=mp.mpf(data('v20hardff_raw',z)['H4'])
    levels=data('v20sing_total',z)['levels']
    hs=[sum(mp.mpf(str(row[k]))for k in ('box','F'))for row in levels]
    h4=np.asarray([*pure,*alt[:2],top,hs[-1]],dtype=object)
    guard=read('v20virt_psummary')
    meta=dict(pure_grid_history=runs,pure_last_shift=vari,
        pure_max_sum_cell_changes=guard['grid']['max_sum_cell_changes'][:3],
        pure_last_face_sum_changes=guard['face_grid']['sum_cell_changes'][-1][:3],
        flavor_grid_H4=flavor['H4'],flavor_last_shift=flavor['last_difference'],
        flavor_max_last_two_shifts=flavor['max_last_two_differences'],
        Fff_reference=fmt(top,29),Fff_grid_minus_reference=fmt(alt[2]-top,13),
        S_box_plus_F=fmt(hs,17),S_last_shift=fmt(hs[-1]-hs[-2],13),
        S_parts={k:levels[-1][k]for k in ('box','F')})
    return h4,meta

def midpoint(pg_files=None):
    z='0.5'
    mp.dps=55
    inputs=saved(z)
    offset=inputs['RV_offset']
    h4,meta=input_colors(z,pg_files)
    rv=assemble(inputs,h4)['RV']
    subset=data('v20vvbulk_partial_983',z)
    partial=numeric(subset['partial_983'])[:,2:]
    miss=rv-partial
    control=miss[[3,5]].copy()
    miss[[3,5]]=mp.zero
    # Distinguish low-order shifts of the previously computed subset
    # from the separate H4 grid variability of this reconstruction.
    smaller=data('v20vvbulk_partial',z)
    singlet=mp.mpf(str(meta['S_parts']['box']))
    assert abs(rv[6,-1]-singlet-mp.mpf(str(meta['S_parts']['F']))-offset[6,-1])<mp.mpf('1e-30')
    part=partition()
    files=[k+'.json'for k in ('v20vvrest_offsets','v20virt_faf','v20hardff_raw','v20sing_total',
        'v20vvbulk_partial_983','v20vvbulk_partition','v20vvbulk_partial','v20rv_wanswer')]
    files+=[k['file'] for k in meta['pure_grid_history']]+['v20virt_psummary.json','v20vvrest_mom_0.5_8_5.json']
    direct_mom=asarray(read('v20vvrest_mom_0.5_8_5')['H4'])
    out=dict(scope='Bare RV only, open z=1/2, CDR, Born dz, b=-epsilon, a=alpha_s/(2*pi). UV is separate.',
        precision='H4 numerical truncations, Fff from the analytic result. No error bounds. H4 changes enter one-to-one in RV b^0. No extrapolation.',
        alternate_H4_moment_minus_selected=fmt(direct_mom-h4[:6],13),
        interpretation='The whole reverse-matched RV is the primary result. The 684-row column is a difference with a low-order graph truncation, not an independent additional calculation. It vanishes identically for FFf and Fff. Never sum the 1824 isolated pairs or the partial 983 rows with the whole RV.',
        colors=COLORS,powers=POWERS,z=z,partition=part,sha256={f:sha256((RES/f).read_bytes()).hexdigest()for f in files},
        H4=fmt(h4,22),inputs=meta,RV_offset0=fmt(offset[:,4],25),RV=fmt(rv,22),
        RV_other_four_grid_shift0=data('v20vvrest_offsets',z)['RV_offset0_other_4D_minus_GPL'],
        graph_subset_983=fmt(partial,16),graph_uncovered_684_by_difference=fmt(miss,16),
        graph_subset_983_shifts=dict(single=smaller['delta_single'],two=smaller['delta_two'],
            three_mass=subset['shift_three_mass'],FFf_box=subset['shift_FFf_box']),
        full_minus_existing_graph_control={k:fmt(u,13)for k,u in zip(('FFf','Fff'),control)},
        S_raw_split=dict(RVq_12=fmt([*rv[6,:4],rv[6,4]-singlet],17),RVs_36=fmt([0,0,0,0,singlet],17)))
    return out

if __name__=='__main__':
    tbl=midpoint()
    for k in ('RV_offset0','H4','RV','graph_uncovered_684_by_difference','full_minus_existing_graph_control'):
        print(k,tbl[k])
    (RES/'v20vvrest_midpoint.json').write_text(json.dumps(tbl,indent=1)+'\n',encoding='utf8')
