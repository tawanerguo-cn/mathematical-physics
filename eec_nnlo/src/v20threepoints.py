"""Three open-angle NNLO EEC evaluations, with no fitted or endpoint corrections."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from functools import lru_cache
from math import fsum,sqrt,hypot,isclose
import json,csv
from mpmath import mp
import lo,nlo
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
COLORS=('FFF','FFA','FAA','FFf','FAf','Fff','S')
NS=(F(64,27),F(16,3),F(12),F(40,9),F(10),F(25,3),F(0))
EM=NS[:6]+(F(40,99),)
Z=(.25,.5,.75)
DEFAULT='v20np5b_table.json'
ARCHIVED='af1bc23594a938742b4494216c09e01d56502695531d312293cc006d0be4debb'

def check(a,b):
    if not isclose(float(a),float(b),abs_tol=2e-9,rel_tol=1e-11):raise ValueError((a,b))
def read(name,files):
    p=RES/name
    raw=p.read_bytes()
    files[p.name]=sha256(raw).hexdigest()
    return json.loads(raw)
def dot(q,weights=EM):
    return fsum(q[c]*float(m)for c,m in zip(COLORS,weights))
@lru_cache(None)
def lower(z):
    """Born->total shift, stripped, using independent lower-order components."""
    import endpoints
    with mp.workdps(45):
        a=lo.stripped(z)
        ff,fa,f=nlo.components(z)
        z3=mp.zeta(3)
        u=mp.mpf('1.5')*ff-21*a/8
        v=mp.mpf('1.5')*fa+(mp.mpf(123)/8-11*z3)*a
        w=mp.mpf('1.5')*f+(4*z3-mp.mpf('5.5'))*a
        d=dict(zip(COLORS,map(float,(u,v,0,w,0,0,0))))
        A,B=float(lo.A(z)),float(nlo.B(z))
        col=endpoints.color_subs(3,5,0)
        r1,r2=(float(endpoints.total(i).subs(col))for i in (1,2))
        check(dot(d),r1*B+(r2-r1*r1)*A)
        return dict(A=A,B=B,B_total=B-r1*A,R1=r1,R2=r2,Born_minus_total=dot(d),shift=d)
def read_np(source,z,files):
    q={}
    for item in read(source,files)['points']:
        if float(F(str(item['z'])))!=z:continue
        c=item['color']
        if c not in ('FFA','FAA')or c in q:raise ValueError('expected one FFA and one FAA per angle')
        a=item['result']
        if all(k in a for k in ('H3','H4','H5')):check(a['total'],fsum(a[k]for k in ('H3','H4','H5')))
        if all(k in a for k in ('B','H5_minus_B','H5')):check(a['H5'],a['H5_minus_B']+a['B'])
        d=dict(born=float(a['total']),scramble_se=a.get('scramble_se'),source=Path(source).name)
        d.update({k:a[k]for k in ('H3','H4','H5','Qpair','Qpair_se','B','B_se','H4_max_cell_change','H4_last_face_change','alternatives')if k in a})
        if 'H4'in item:d['H4_checks']=item['H4']
        if 'bulk'in item and 'Qpair'in item and files[Path(source).name]==ARCHIVED:
            b=item['bulk']
            d['B_main_minus_other']=b['main']['mean'][0]-b['other']['mean'][0]
            d['B_prefix_minus_full']=b['prefix']['mean'][0]-b['all']['mean'][0]
            d['replicas']=b.get('replicas')
            d['profile_delta']={key:b[key]['mean'][0]-a['B']+
                  item['Qpair'][key]['mean']-a['Qpair']for key in ('main','other')}
        q[c]=d
    if set(q)!={'FFA','FAA'}:raise ValueError('missing FFA or FAA')
    return q
def sampling(q,z,files,original):
    # Only the pair contribution at the two off-centre angles shares scrambles.
    # The blocks in B and both half-angle estimates use disjoint seed sets.
    W=(float(EM[1]),float(EM[2]))
    er=[q[c]['scramble_se']for c in ('FFA','FAA')]
    if any(u is None for u in er):return {'warning':'Missing scramble diagnostics in replacement file.'}
    s=[u*v for u,v in zip(W,er)]
    d=dict(FFA=s[0],FAA=s[1],independent_proxy=hypot(*s),linear_scale=sum(s))
    if not original:
        d['warning']='No seed-level information for replacement table. Proxies only.'
        return d
    import numpy as np
    blocks=[]
    def seeds(names):
        vv=[read(name+'.json',files)for name in names]
        a=[r['seed']for k in vv for r in k['replicas']]
        assert len(a)==len(set(a))
        assert all(not set(a).intersection(s)for s in blocks)
        blocks.append(set(a))
        return vv
    for i in (1,2):
        k=11 if z==.5 else 10
        if i==2 and z==.5:seeds(['v20np5b_test','v20np5b_cross'])
        else:seeds([f'v20np5b_c{i}_{z}_{p}_{k}'for p in ('main','other')])
    raw=seeds([f'v20np5b_qpair_{z}_{p}'for p in ('main','other')])
    if z==.5:
        seeds(['v20np5_test'])
        cov=0.
    else:
        v=[]
        for t in raw:
            for r in t['replicas']:
                v.append([r['mean'][j][1]+t['control'][j]*(r['mean'][j][0]-t['reference'][j][0])for j in (1,2)])
        v=np.array(v)
        C=np.cov(v.T,ddof=1)/len(v)
        for j,c in enumerate(('FFA','FAA')):
            check(v[:,j].mean(),q[c]['Qpair'])
            check(sqrt(C[j,j]),q[c]['Qpair_se'])
        cov=float(C[0,1])
        d['paired_count']=len(v)
    d.update(qpair_mean_cov=cov,disjoint_seed_counts=list(map(len,blocks)),
         FFA_FAA_scramble_se=sqrt(sum(x*x for x in s)+2*W[0]*W[1]*cov))
    return d
def point(z,np_file=DEFAULT):
    z=float(F(str(z)))
    if z not in Z:raise ValueError('precomputed at 1/4, 1/2, 3/4 only')
    h=str(z);files={}
    def load(name):return read(name+'.json',files)
    q=read_np(np_file,z,files)
    sc=sampling(q,z,files,files[Path(np_file).name]==ARCHIVED)
    a=load('v20pure_three')['points'][h];d=a['stability']
    check(a['FFF'],sum(a[k]for k in ('H3','H4','H5')))
    q['FFF']=dict(born=a['FFF'],source='v20pure_three.json',H4_variation=d['H4'],
        interior_last_abs_change=d['interior']['last_absolute_change_sum'],
        endpoints_last_abs_change=d['endpoints']['last_absolute_change_sum'],
        gg_scramble_se=d['gg_scramble_se'],exchange_scramble_se=d['exchange_scramble_se'],
        pole_residual=a['nu_residual'][-1])
    alt=next(a for a in load('v20ab_closure')if a['z']==z)
    if z==.5:
        a=load('v20ab_half')
        check(a['FFf'],a['known_except_real']+a['full_real_nu_minus3_to_zero'][-1])
        d=dict(source='v20ab_half.json',alternate_change=a['alt_difference'],
               sum_abs_block_changes=a['sum_abs_block_changes'],pole_error=a['pole_differences'])
    else:
        key='1_4'if z==.25 else'3_4'
        name=f'v20ab_any_{key}_0'
        a=load(name)
        check(a['FFf'],a['known']+a['PP'][-1]+a['PS'][-1]+a['SS'])
        check(a['known'],alt['known_except_real_series'])
        probe=load('v20ab_anglecheck_'+key)
        assert a['z']==probe['z']==z
        d=dict(source=name+'.json',pole_error=a['pole_error'],PS_embedded=a['PS_embedded_abs_sum'],
             SS_embedded=a['SS_embedded_abs_sum'],node_check=max(probe[i][0]for i in ('PP','PS','SS')))
    q['FFf']=dict(born=a['FFf'],minus_old_mass=a['FFf']-alt['FFf_reassembled'],**d)
    a=load('v20na_three')['rows'][h];d=a['best']
    check(d['total'],sum(d[k]for k in ('H3','H4','H5')))
    q['FAf']=dict(born=d['total'],source='v20na_three.json',H4_variation=a['H4_cell_variation'],
        last_grid_delta=a['totals'][-1]-a['totals'][-2],all_grids=a['totals'],nu_residual=d['nu_error'][-1],
        max_log_shift=max(abs(s-d['total'])for k,s in d['log_shift_check']))
    a=load('v20hardff_raw')['points'][h]
    check(a['total'],sum(float(a[k])for k in ('H3','H4','H5')))
    q['Fff']=dict(born=float(a['total']),source='v20hardff_raw.json',abs_gap=a['abs_gap'])
    if z==.25:
        name='v20threepoints_s'
        a=load(name)
        b=a['low']
    else:
        name='v20sing_total'
        a=load(name)['points'][h];b=a['levels'][1]
    d=a['high']
    check(d['S'],fsum(d[k]for k in ('qqg','ggg','Bqq','Bqg','Bgg','GP','F','RR_same','RR_cross','RR_qg')))
    check(d['SU3_nf5'],d['S']*40/99)
    q['S']=dict(born=d['S'],source=name+'.json',RR_se=d['rr_sampling_se'],RR_half_change=d['rr_half_difference'],
                nonreal_change=d['nonreal']-b['nonreal'],minus_level2=d['S']-b['S'])
    low=lower(z)
    born={i:q[i]['born']for i in COLORS}
    total={i:born[i]-low['shift'][i]for i in COLORS}
    if all('profile_delta'in q[c]for c in ('FFA','FAA')):
        sc['profile_NS']={key:dot(born,NS)+fsum(float(EM[j])*q[c]['profile_delta'][key]
                  for j,c in ((1,'FFA'),(2,'FAA')))for key in ('main','other')}
        check(dot(born,NS),fsum(sc['profile_NS'].values())/2)
        sc['prefix_NS']=dot(born,NS)+fsum(float(EM[j])*q[c]['B_prefix_minus_full']
                  for j,c in ((1,'FFA'),(2,'FAA')))
    def summary(d):
        return dict(stripped=d,weighted={k:d[k]*float(w)for k,w in zip(COLORS,EM)},
                    non_singlet=dot(d,NS),EM=dot(d))
    return dict(z=z,lower=low,Born=summary(born),total=summary(total),diagnostics={i:q[i]for i in COLORS},sampling=sc,hashes=files)

def evaluate(z,normalization='Born',charge_ratio='1/11',np_file=DEFAULT):
    """SU(3), nf=5, a=alpha_s/(2pi), dz. Pass charge_ratio=0 for nonsinglet."""
    if normalization not in ('Born','total'):raise ValueError('use Born or total')
    a=point(z,np_file)[normalization]
    return a['non_singlet']+float(F(40,9)*F(str(charge_ratio)))*a['stripped']['S']

def report(np_file=DEFAULT):
    from v20threepoints_ref import compare,sources
    files={}
    rows={}
    for z in Z:
        x=point(z,np_file)
        files.update(x.pop('hashes'))
        x['references']=compare(x,files)
        rows[str(z)]=x
    src=sources(files)
    return dict(scope='Ordered open dz, a=alpha_s(Q)/(2*pi), NNLO coefficient of a^3. No endpoint distributions. No calibration to references.',
        warnings=['Finite numerical estimates. Displayed machine digits are for reproducibility, not precision.',
        'Scramble diagnostics omit deterministic quadrature, unobserved tails, low side grids, subtraction and precision effects.',
        'The external figures give bin values with unverified charge structure. The fit is approximate.'],
        color_order=COLORS,weights_ns=list(map(str,NS)),weights_em=list(map(str,EM)),
        FFA_FAA_source=Path(np_file).name,hashes=files,reference_metadata=src,points=rows)
def write(np_file=DEFAULT):
    out=report(np_file)
    (RES/'v20threepoints.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
    rows=[]
    for h,x in out['points'].items():
        for norm in ('Born','total'):
            y=x[norm]
            row={'z':h,'normalization':norm,**y['stripped'],'SU3_nf5_NS':y['non_singlet'],'SU3_nf5_EM':y['EM'],
                'EM_minus_NS':y['weighted']['S'],'FFA_scaled_SE':x['sampling'].get('FFA'),
                'FAA_scaled_SE':x['sampling'].get('FAA'),'FFA_FAA_scramble_SE':x['sampling'].get('FFA_FAA_scramble_se'),
                'AF':x['references']['AF'][norm],'Fig1708_v7':x['references']['Fig1708_v7'][norm]}
            rows.append(row)
        y=x['Born'];print(h,*(round(y[k],4)for k in ('non_singlet','EM')),
            'AF,Fig1708',*(round(x['references'][k]['Born'],3)for k in ('AF','Fig1708_v7')),flush=True)
    with (RES/'v20threepoints.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    from v20threepoints_note import write_note
    write_note(out)
    return out
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--np-file',default=DEFAULT,help='v20np5b_table-compatible JSON filename in results/ or absolute path')
    write(p.parse_args().np_file)
