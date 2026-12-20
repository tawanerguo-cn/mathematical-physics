"""Nine open-angle NNLO coefficients. Keep direct estimates and all calibrations separate."""
from v20ninepair_base import single
if __name__=='__main__':single()
from v20threepoints import RES,NS,EM,COLORS,lower,check,F,dot,read
from v20threepoints_ref import fit,locate,lp,average
from math import fsum,isfinite,log,pi
import json,csv

CENTRAL=(.25,.5,.75)
Z=(.01,.05,.1,*CENTRAL,.9,.95,.99)
W=dict(zip(COLORS,map(float,EM)))
def scalar(x):
    v=float(x)
    if not isfinite(v):raise ValueError('nonfinite coefficient')
    return v
def first_three_diagnostics(row):
    """Separate quadrature and sampling sensitivities. The data do not provide a joint bound."""
    d=row['diagnostics'];pair=row['direct_pair']
    fff=d['FFF'].get('grid_changes_abs',{})
    ffa=d['FFA'].get('stability',{})
    faa=d['FAA']
    if not fff or not ffa:return
    old=pair.get('H4_checks',{})
    b=old.get('last_cell_change_sum',[None]*3)
    f=old.get('face_change_sum',[None]*3)
    cells=[fff.get('H4_bulk',fff.get('H4')),d['FFA'].get('H4_cell_change',ffa.get('H4_last_cell_changes',b[1])),
           faa.get('H4_absolute_cell_changes',faa.get('H4_cell_change',b[2]))]
    faces=[fff.get('H4_face'),d['FFA'].get('H4_face_change',ffa.get('H4_last_face_change',f[1])),
           faa.get('H4_absolute_face_changes',f[2])]
    if any(v is None for v in cells):return
    def weight(v):
        return fsum(float(a)*abs(b)for a,b in zip(EM,v)if b is not None)
    g=dict(H4_cell_l1=cells,H4_face_l1=faces,H4_weighted_cell_l1=weight(cells),H4_weighted_face_l1=weight(faces),
        scope='Selected FFF,FFA,FAA in order. Only available displacement sums are included. Central FFF sources aggregate their H4 changes. No bound.')
    if 'LC_H5'in faa:
        g.update(LC_raw_to_primary_NS=3*(faa['LC_H5']-faa['LC_raw']),
           LC_scramble_se_NS=3*faa['LC_se'],LC_raw_scramble_se_NS=3*faa['LC_raw_se'])
        if 'extrema'in faa:g['LC_scramble_span_NS']=3*(faa['extrema'][1]-faa['extrema'][0])
    return g
def index(d,c=None):
    table=d.get('points',d.get('rows',d))
    if c is not None and c in table:table=table[c]
    ans={}
    it=enumerate(table)if isinstance(table,list)else table.items()
    for ix,r in it:
        if not isinstance(r,dict):continue
        try:z=float(F(str(r.get('z',ix))))
        except (ValueError,ZeroDivisionError):continue
        if z not in Z:continue
        if isinstance(table,list):
            if 'z'not in r:raise ValueError(('missing angle',ix))
        else:
            try:k=float(F(str(ix)))
            except (ValueError,ZeroDivisionError):k=z
            if k!=z:raise ValueError(('mismatched angle',ix,z))
        if z in ans:raise ValueError(('duplicate angle',z))
        ans[z]=r
    return ans
def parts(c,r,field='total'):
    v=scalar(r[field])
    if all(k in r for k in ('H3','H4','H5')):
        check(v,fsum(scalar(r[k])for k in ('H3','H4','H5')))
    if all(k in r for k in ('H5_3g','H5_exchange','H5')):
        check(r['H5'],scalar(r['H5_3g'])+scalar(r['H5_exchange']))
    if c=='S' and 'SU3_nf5'in r:check(v*W[c],r['SU3_nf5'])
    return v
def summary(d):
    return dict(stripped=d,weighted={k:d[k]*W[k]for k in COLORS},
                non_singlet=dot(d,NS),EM=dot(d))
def central_correlation(z,get,mix,lc=None):
    """Shared exchange scrambles in the matched FFF and FFA runs."""
    import statistics
    tag={.25:'quarter',.5:'half',.75:'threequarter'}[z]
    src='v20ident_'+tag
    d=get(src)
    y=get('v20pure_three')['points'][str(z)]
    rows=[r[-1]for r in d['local_replicates']]
    n=len(rows)
    if mix['sources']['identity']!=src:raise ValueError(('exchange source changed',z))
    for x in rows+[d['total_means'][-1]]:check(x[0]+2*x[1]+4*x[2],0)
    check(d['total_means'][-1][0],y['H5_exchange'])
    check(d['total_means'][-1][1],mix['H5_exchange'])
    cols=list(zip(*rows))
    mat=[[statistics.covariance(x,w)/n for w in cols]for x in cols]
    for i,se in enumerate(d['shift_scatter_over_sqrt_count'][-1]):check(mat[i][i],se**2)
    check(mat[0][0],y['stability']['exchange_scramble_se']**2)
    check(mat[1][1],mix['scramble_se']['exchange']**2)
    vx=y['stability']['gg_scramble_se']**2+mat[0][0]
    vy=mix['scramble_se']['combined']**2
    return propagate(src,n,mat,vx,vy,y,mix,lc)

def side_correlation(z,y,mix,cov,lc=None):
    """One angle of the joint exchange covariance from v20mixnine."""
    ix=[cov['order'].index([z,c])for c in COLORS[:3]]
    mat=[[cov['matrix'][i][j]for j in ix]for i in ix]
    for row in mat:check(row[0]+2*row[1]+4*row[2],0)
    a=y['diagnostic']
    if abs(a['exchange_stderr']**2-mat[0][0])>1.e-7:
        return dict(scope='The FFF and FFA snapshots use different exchange batches. No cross-colour combination.')
    check(mat[1][1],mix['scramble_se']['exchange']**2)
    vx=a['random_stderr']**2;vy=mix['scramble_se']['combined']**2
    return propagate('v20mixnine',len(cov['seeds']),mat,vx,vy,y,mix,lc)

def propagate(src,n,mat,vx,vy,y,mix,lc):
    vxy=mat[0][1]
    val=dict(source=src,shared_exchange_covariance=mat,exchange_samples=n,
         matched_FFF_FFA_covariance=[[vx,vxy],[vxy,vy]],
         scope='Matched H5 only. Exchange covariance estimated from common seeds. Other blocks treated as uncorrelated.')
    if lc and 'LC_H5'in lc and 'LC_se'in lc:
        check(lc['LC_H5'],y['H5']+2*mix['H5']+4*lc['H5'])
        vl=scalar(lc['LC_se'])**2
        vxz=-(vx+2*vxy)/4;vyz=-(vxy+2*vy)/4
        vz=(vx+4*vy+4*vxy+vl)/16
        C=[[vx,vxy,vxz],[vxy,vy,vyz],[vxz,vyz,vz]]
        se2=(17/27)**2*vx+(2/3)**2*vy+2*(17/27)*(2/3)*vxy+9*vl
        check(se2,fsum(float(EM[i]*EM[j])*C[i][j]for i in range(3)for j in range(3)))
        val.update(matched_FFF_FFA_FAA_covariance=C,LC_H5=lc['LC_H5'],LC_se=lc['LC_se'],
                 FAA_se=vz**.5,weighted_three_se=se2**.5,weighted_coefficients_FFF_FFA_LC=['-17/27','-2/3','3'])
    return val

def cmex_correlation(z,y,mix,p,lc):
    mat=p['covariance']
    check(mat[0][0],y['diagnostic']['exchange_stderr']**2)
    check(mat[1][1],mix['scramble_se']['exchange']**2)
    vx=y['diagnostic']['random_stderr']**2;vy=mix['scramble_se']['combined']**2
    return propagate('v20cmex_nine',None,mat,vx,vy,y,mix,lc)

def combine_outer(z,t,y,mix,direct,cov,corrected=None):
    """Apply an independent LC channel to the exact FFF and FFA inputs actually selected."""
    fresh=dict(t)
    fresh['H5_FFF']=y['H5'];fresh['H5_FFA']=mix['H5']
    fresh['H5']=(t['LC_H5']-y['H5']-2*mix['H5'])/4
    if z not in CENTRAL:
        fresh['H3']=direct['H3'];fresh['H4']=direct['H4']
        fresh['H4_source']='v20nine_pair'
        fresh['H4_absolute_cell_changes']=direct['H4_cell_change']
    fresh['total']=fsum(fresh[k]for k in ('H3','H4','H5'))
    if 'LC_raw'in t:
        fresh['H5_raw']=(t['LC_raw']-y['H5']-2*mix['H5'])/4
        fresh['total_raw']=fsum(fresh[k]for k in ('H3','H4','H5_raw'))
    cc=cmex_correlation(z,y,mix,corrected,fresh)if corrected else side_correlation(z,y,mix,cov,fresh)
    if 'FAA_se'not in cc:raise ValueError(('unsynchronized exchange snapshots',z))
    fresh['sem']=cc['FAA_se']
    if 'LC_raw_se'in t:
        fresh['sem_raw']=(cc['FAA_se']**2+(t['LC_raw_se']**2-t['LC_se']**2)/16)**.5
    return fresh

def normalized(z,born):
    d=lower(z)
    total={k:born[k]-d['shift'][k]for k in COLORS}
    b,t=summary(born),summary(total)
    for k in ('non_singlet','EM'):check(b[k]-t[k],d['Born_minus_total'])
    return dict(Born=b,total=t,lower=d)

def refs(row,hashes):
    # Reconstruct the curve difference even when AF is unavailable within a bin.
    z=row['z'];d=row['lower'];a=.118/(2*pi)
    bins=[]
    for r in locate(z,'1708',hashes):
        l,h=r['z_lo'],r['z_hi']
        width=(r['chi_deg_hi']-r['chi_deg_lo'])*pi/180
        val=width*(r['curve_NNLO']-r['curve_NLO'])/((h-l)*a**3)
        shift=d['R1']*r['B_analytic']+(d['R2']-d['R1']**2)*r['A_analytic']
        born=val+shift
        for y,s in ((val,'Cbar_Fig1'),(born,'C_Fig1_using_known_lower_orders')):
            if abs(y-r[s])>max(1.e-8,3.e-10*abs(y)):raise ArithmeticError((z,y,r[s]))
        v7=born+lp(z)-average(l,h,lp)
        bins.append(dict(z_lo=l,z_hi=h,C_total_bin=val,C_Born_bin=born,
             readout_sensitivity=r['Cbar_readout_sensitivity'],Born_v7=v7,
             Born_logit=born*(h-l)/(z*(1-z)*log(h*(1-l)/(l*(1-h))))))
    def compare(v):
        return dict(Born=v,total=v-d['Born_minus_total'],NS_minus_ref=row['Born']['non_singlet']-v,
                    EM_minus_ref=row['Born']['EM']-v)
    def mean(k):return fsum(b[k]for b in bins)/len(bins)
    return dict(AF=compare(fit(z)+d['Born_minus_total'])if .01<=z<=.98 else None,
          Fig1708_v7=compare(mean('Born_v7')),Fig1708_logit=compare(mean('Born_logit')),
          Fig1708_flat=compare(mean('C_Born_bin')),Fig1708_bins=bins,
          Fig1708_adjacent_gap=abs(bins[0]['Born_v7']-bins[1]['Born_v7'])if len(bins)==2 else None)
def copy_fields(d,names):return {k:d[k]for k in names if k in d}
def strip_details(c,d):
    if c=='FFF':return d['diagnostic']
    if c=='FAf':return {k:v for k,v in d.items()if k not in ('total','z','H5_changes')}
    return {k:v for k,v in d.items()if not isinstance(v,(list,dict))and k not in ('total','z')}
def pair_checks(r):
    a=copy_fields(r,('H3','H4','H5','B','shift','Qpair','scramble_se','Q_residual','Q_residual_se',
         'B_residual','B_residual_se','map_name','qbits','bbits','H4_grid','H4_cell_change',
         'profiles','profile_gap','prefix','triangle_crosscheck','B_taper_with_reference','B_taper_without_reference',
         'batches','double_batch_gap','smooth_total'))
    check(r['H5'],r['B']+r['shift']+r['Qpair'])
    for k in ('Qpair','B'):
        t=r['diagnostics'][k]
        a[k+'_diagnostic']=copy_fields(t,('replicas','max_point_full_mean','strict_abs_total','top4_abs_total','profile_gap',
                                      'double_batch_gap','leave_one_replica_range','smooth'))
        a[k+'_diagnostic']['se']=t['all']['se'][0]
    return a

def refined_faf(row,t,h):
    """Use the four precomputed H4 grids as a unit. No external reference enters the sum."""
    if t['z']!=row['z'] or h['z']!=row['z']:raise ValueError('FAf angle mismatch')
    if t['base_order']!=h['best']or t['face_order']!=h['grids']['10_7']['face_order']:
        raise ValueError('incompatible FAf H4 base grid or faces')
    for a,b in zip(t['base_H4'],h['H4'][3:],strict=True):check(a,b)
    for a,b in zip(t['face_change'],h['face_change_sum'][3:],strict=True):check(a,b)
    expected=((10,7),(12,9),(15,11),(18,13))
    levels=[]
    for n,m in expected:
        q=t['grids'][f'{n}_{m}_1.0']
        if [n,m]!=[q['n'],q['m']]or q['ex']!=[1.12,1.03,1.0] or [r['part']for r in q['rows']]!=list(range(6)):
            raise ValueError(('mismatched FAf H4 grid',n,m))
        for j in range(3):
            k=j+3
            v=fsum(r['bulk'][j]for r in q['rows'])+fsum(r[k]for r in h['faces'][str(t['face_order'])]['values'])-fsum(r[k]for r in h['ct'])
            check(q['H4'][j],v)
            check(q['audit_l1'][j],fsum(r['audit_l1'][j]for r in q['rows']))
        check(q['Fff_minus_reference'],q['H4'][2]-t['Fff_reference'])
        levels.append(dict(orders=[n,m],H4=q['H4'][1],Fff_minus_independent=q['Fff_minus_reference'],
                           n_quad=sum(r['quad']for r in q['rows']),precision_change_l1=q['audit_l1'][1]))
    check(t['Fff_reference'],h['H4'][5]-h['Fff_minus_reference'])
    check(levels[0]['H4']-h['H4'][4],t['grids']['10_7_1.0']['diff_vs_six_color'][1])
    v=levels[-1]['H4'];shift=v-row['H4']
    total=fsum((row['H3'],v,row['H5']))
    check(total,row['total']+shift)
    grid_delta=v-levels[-2]['H4']
    cells=t['grids']['18_13_1.0']['rows'];previous=t['grids']['15_11_1.0']['rows']
    cell_l1=fsum(abs(r['bulk'][1]-s['bulk'][1])for r,s in zip(cells,previous,strict=True))
    face_l1=t['face_change'][1];audit=levels[-1]['precision_change_l1']
    delta=fsum((grid_delta,row['grid_change'],-row['H4_change']))
    check(delta,grid_delta+fsum(row['H5_changes'].values()))
    variation=fsum(map(abs,row['H5_changes'].values()))+cell_l1+face_l1+audit
    sensitivity=max(abs(delta),row['log_shift_variation'],variation)
    diag=strip_details('FAf',row)
    legacy={k:diag.pop(k)for k in list(diag)if k.startswith('H4')or k in ('coarse_total','grid_change','abs_grid_change',
          'component_variation','diagnostic_scale','diagnostic_fraction','reliability')}
    diag.update(H4=v,H4_at_source=row['H4'],H4_shift=shift,H4_source='v20ninepair_fgrid.json',
        H4_grid=levels[-1]['orders'],H4_checks=levels,H4_cell_variation=cell_l1,H4_face_variation=face_l1,
        H4_face_order=t['face_order'],H4_precision_variation=audit,H4_change=grid_delta,
        H4_baseline_l1=t['grids']['10_7_1.0']['l1_vs_six_color'][1],H5_changes=row['H5_changes'],
        coarse_total=total-delta,grid_change=delta,abs_grid_change=abs(delta),component_variation=variation,
        diagnostic_scale=sensitivity,diagnostic_fraction=sensitivity/abs(total),at_source=legacy,
        reliability='四体取独立三味核的双端加密网格，保留原三体和五体。末两档变化、面变化和抽查精度变化均为诊断量。')
    return total,diag

def report(partial=False,prefer='matched'):
    if prefer not in ('matched','direct'):raise ValueError('unknown selection')
    hashes={};tables={}
    def get(name,optional=False):
        if name in tables:return tables[name]
        f=name+'.json'
        if optional and not (RES/f).is_file():return {}
        tables[name]=read(f,hashes)
        return tables[name]
    base=index(get('v20threepoints'))
    if set(base)!=set(CENTRAL):raise ValueError('incomplete primary three')
    oldpair=index(get('v20nine_pair',partial))
    main={'FFF':'v20nine_FFF','FFf':'v20nine_flavor','FAf':'v20nine_FAf','Fff':'v20nine_flavor','S':'v20nine_S'}
    if partial and not (RES/'v20nine_FFF.json').exists():main['FFF']='v20ninepure_progress'
    tab={}
    for c,n in main.items():
        v=get(n,partial)
        if v.get('color',c)!=c:raise ValueError(('unexpected channel',n,c))
        tab[c]=index(v,c)
    mix_mid=index(get('v20mix_three',True))
    mix_side=index(get('v20mixnine',True))
    from v20ninepair_exchange import apply,joint
    corr=get('v20cmex_nine',True)
    updates=apply(corr,Z,tab['FFF'],mix_mid,mix_side,partial)if corr else {}
    lc_name='v20np5fa_summary'
    if partial and not (RES/(lc_name+'.json')).is_file():lc_name='v20np5fa_pilot'
    lc=index(get(lc_name,True))
    outer_name='v20np5fa_outer'
    if not (RES/(outer_name+'.json')).exists()and (RES/'v20np5fa_outer099.json').exists():
        outer_name='v20np5fa_outer099'
    outer=index(get(outer_name,True))
    if set(outer)&set(CENTRAL):raise ValueError('unexpected central angle in outer LC archive')
    fa_doc=get('v20ninepair_fgrid',True)
    if fa_doc and tuple(fa_doc['colors'])!=COLORS[3:6]:raise ValueError('unexpected flavour order')
    fa_grids=index(fa_doc)
    pgrid=get('v20ninepair_pgrid',True)
    points={};missing={};alerts=[]
    for z in Z:
        key=str(z);allroutes={c:{}for c in COLORS};selected={};diag={}
        ex=updates.get(z,{}).get('exchange')
        def amended(c,n):
            r=updates.get(z,{}).get('inputs',{}).get(c)
            if r and r['state']!='corrected':
                allroutes[c][n]=r['original_total']
                return n+'+v20cmex_nine'
            return n
        for c,n in main.items():
            if z in tab[c]:
                n=amended(c,n)
                row=tab[c][z];val=parts(c,row)
                allroutes[c][n]=val;selected[c]=n;diag[c]=strip_details(c,row)
            if z in base:
                allroutes[c]['v20threepoints']=base[z]['Born']['stripped'][c]
                if partial and c not in selected:
                    selected[c]='v20threepoints';diag[c]=base[z]['diagnostics'][c]
        if z==.99 and z in fa_grids and 'FAf'in selected and z in oldpair:
            t=fa_grids[z]
            if 'H4'in t['grids'].get('18_13_1.0',{}):
                newval,diag['FAf']=refined_faf(tab['FAf'][z],t,tables['v20nine_pair']['h4'][key])
                selected['FAf']+='+v20ninepair_fgrid.H4'
                allroutes['FAf'][selected['FAf']]=newval
        oldname='v20threepoints'if z in base else 'v20nine_pair'
        direct={}
        for c in ('FFA','FAA'):
            if z in base:
                val=base[z]['Born']['stripped'][c];d=base[z]['diagnostics'][c]
            elif z in oldpair and c in oldpair[z]:
                v=oldpair[z][c]
                if v['color']!=c or v['z']!=z:raise ValueError(('different trial',c,z))
                val=parts(c,v);d=pair_checks(v)
            else:continue
            allroutes[c][oldname]=val;selected[c]=oldname;direct[c]=diag[c]=d
        alt={}
        mix,name=(mix_mid,'v20mix_three')if z in CENTRAL else (mix_side,'v20mixnine')
        if z in mix:
            name=amended('FFA',name)
            t=mix[z];val=parts('FFA',t,'FFA');allroutes['FFA'][name]=val
            alt['FFA']=copy_fields(t,('H3','H4','H5','H5_3g','H5_exchange','scramble_se','nu_residual','stability','sources'))
            if z not in CENTRAL and 'FFA'in direct and t['sources']['H4']=='v20nine_pair.json':
                check(t['H3'],direct['FFA']['H3'])
                new=direct['FFA']['H4']
                if abs(t['H4']-new)>1.e-7:
                    h=tables['v20nine_pair']['h4'][key]
                    alt['FFA'].update(H4_at_source=t['H4'],H4=new,H4_grid=h['best'],
                           H4_cell_change=h.get('last_cell_change_sum',[None]*6)[1],H4_face_change=h['face_change_sum'][1])
                    name+='+v20nine_pair.H4'
                    allroutes['FFA'][name]=fsum([t['H3'],new,t['H5']])
            if prefer=='matched':selected['FFA']=name;diag['FFA']=alt['FFA']
        if z in outer and z in mix and z in tab['FFF']and 'FAA'in direct:
            if 'total'in outer[z]:allroutes['FAA'][outer_name]=parts('FAA',outer[z])
            cov=tables['v20mixnine'].get('side_covariance_exchange')
            y=tab['FFF'][z]
            if ex or cov and 'matched_FFF_FFA_covariance'in side_correlation(z,y,mix[z],cov):
                lc[z]=combine_outer(z,outer[z],y,mix[z],direct['FAA'],cov,ex)
            elif not partial:raise ValueError(('missing joint exchange inputs',z))
        if z in lc:
            lname=lc_name if z in CENTRAL else outer_name+'+current_H5'
            if ex and z in CENTRAL:
                allroutes['FAA'][lname]=parts('FAA',lc[z])
                lc[z]=combine_outer(z,lc[z],tab['FFF'][z],mix[z],direct['FAA'],None,ex)
                lname+='+v20cmex_nine'
            t=lc[z];val=parts('FAA',t);allroutes['FAA'][lname]=val
            alt['FAA']=copy_fields(t,('H3','H4','H5','sem','H5_raw','total_raw','sem_raw','H4_source','H4_last_change',
                   'H4_absolute_cell_changes','H5_FFF','H5_FFA','LC_H5','LC_se','LC_raw','LC_raw_se','scale',
                   'scale_tests','pole_check','pole_se','pair_delta','counter_delta','deterministic',
                   'prefixes','extrema','H4_absolute_face_changes','H4_level'))
            if prefer=='matched':selected['FAA']=lname;diag['FAA']=alt['FAA']
        todo=[c for c in COLORS if c not in selected]
        if len(direct)<2:todo.append('direct FFA/FAA')
        if todo:
            missing[key]=todo
            if not partial:raise ValueError(('incomplete point',z,todo))
            continue
        refine=None
        if z==.99 and pgrid:
            from v20ninepair_select import diagnostics,apply as adopt
            h=tables['v20nine_pair']['h4'][key]
            refine=diagnostics(pgrid,h,hashes['v20nine_pair.json'])
            if prefer=='matched'and 'FAA'in alt and 'FFA'in alt:
                adopt(refine,selected,allroutes,diag,h)
        born={c:allroutes[c][selected[c]]for c in COLORS}
        raw=dict(born)
        for c in ('FFA','FAA'):raw[c]=allroutes[c][oldname]
        delta={c:born[c]-raw[c]for c in ('FFA','FAA')}
        delta_ns=fsum(W[c]*d for c,d in delta.items())
        y=normalized(z,born);s=summary(raw)
        check(y['Born']['non_singlet']-s['non_singlet'],delta_ns)
        detail=dict(Born=s,diagnostics=direct,primary_minus_direct=delta,NS_shift=delta_ns,
                 sampling=base[z]['sampling']if z in base else oldpair[z]['weighted'])
        detail['H5_comparison']={}
        for c,u in alt.items():
            if 'H5'not in direct[c]or 'H5'not in u:continue
            diff=u['H5']-direct[c]['H5']
            se=u.get('sem')if c=='FAA'else u['scramble_se']['combined']
            item=dict(matched=u['H5'],direct=direct[c]['H5'],matched_minus_direct=diff)
            if se is not None:
                proxy=(se**2+direct[c]['scramble_se']**2)**.5
                item.update(scramble_proxy=proxy,ratio=diff/proxy if proxy else None)
            detail['H5_comparison'][c]=item
        if z in base:
            # Previous three-point sampling refers to the old flavour estimates as well.
            detail['current_minus_archived']=dict((c,born[c]-base[z]['Born']['stripped'][c])for c in COLORS)
            detail['previous_Born_NS']=base[z]['Born']['non_singlet']
        else:
            pair=tables['v20nine_pair']
            h=pair['h4'][key]
            detail['H4_checks']=copy_fields(h,('best','face_change_sum','last_grid_change','last_cell_change_sum','Fff_minus_reference'))
            if 'H4_at_source'in alt.get('FFA',{}):
                alerts.append(dict(z=z,color='FFA',source_H4=alt['FFA']['H4_at_source'],pair_H4=h['H4'][1],adopted='pair'))
            for c,val in [('FFF',tab['FFF'][z].get('H4')),('FFA',alt.get('FFA',{}).get('H4'))]:
                i=COLORS.index(c)
                if val is not None and abs(val-h['H4'][i])>1.e-7:
                    alerts.append(dict(z=z,color=c,source_H4=val,pair_H4=h['H4'][i],adopted=selected[c]))
            hist=pair.get('lower_stages',{}).get(key,{})
            detail['H5_changes']={p:{c:direct[c]['H5']-v['points'][c]['H5']for c in direct}
                                  for p,v in hist.items()if v.get('points')}
        row=dict(z=z,**y,sources=selected,routes=allroutes,diagnostics=diag,direct_pair=detail,alternate_inputs=alt)
        if refine:
            change=fsum(W[c]*diag[c].get('H4_shift',0)for c in ('FFA','FAA'))
            row['pair_H4_update']=dict(refine,applied_change=change,NS_at_base_H4=y['Born']['non_singlet']-change)
            if change:
                check(change,refine['weighted_change'])
                check(delta_ns-change,fsum(W[c]*item['matched_minus_direct']for c,item in detail['H5_comparison'].items()))
        if 'H4_shift'in diag['FAf']:
            change=W['FAf']*diag['FAf']['H4_shift']
            row['FAf_H4_update']=dict(weighted_change=change,previous_Born_NS=y['Born']['non_singlet']-change,
               previous_Born_EM=y['Born']['EM']-change,previous_total_NS=y['total']['non_singlet']-change,
               previous_total_EM=y['total']['EM']-change)
            before_pair=y['Born']['non_singlet']-row.get('pair_H4_update',{}).get('applied_change',0)
            row['H4_trace_Born_NS']=dict(original=before_pair-change,after_FAf=before_pair,
                after_FFA_FAA=y['Born']['non_singlet'])
        if ex:
            row['exchange_update']=updates[z]
            if z in mix and z in tab['FFF']:
                cc=cmex_correlation(z,tab['FFF'][z],mix[z],ex,lc.get(z))
                row['central_sampling'if z in CENTRAL else'side_sampling']=cc
                if 'FAA_se'in cc:check(cc['FAA_se'],lc[z]['sem'])
        elif z in CENTRAL and z in mix:
            row['central_sampling']=cc=central_correlation(z,get,mix[z],lc.get(z))
            if 'FAA_se'in cc:check(cc['FAA_se'],lc[z]['sem'])
        elif z not in CENTRAL and z in mix and tables.get('v20mixnine',{}).get('side_covariance_exchange'):
            row['side_sampling']=side_correlation(z,tab['FFF'][z],mix[z],
                                      tables['v20mixnine']['side_covariance_exchange'],lc.get(z))
        row['references']=refs(row,hashes)
        row['three_grid_diagnostics']=first_three_diagnostics(row)
        points[key]=row
    out=dict(scope='Open dz. Coefficient of (alpha_s(Q)/(2 pi))^3. Ordered pairs. No endpoint distributions or fitted adjustments.',
        warnings=['Finite estimates and diagnostic shifts. Digits in JSON and CSV do not measure accuracy.',
          'Paired-route differences share hard inputs. If FAA is inferred from LC, FFF and FFA, all three are correlated.',
          'Scramble SE omits deterministic grid errors, unobserved tails, and input systematics. No seven-channel confidence interval.',
          'Reference bins are independent of the calculation. The reconstructed point value assumes a constant Born-minus-leading-power residual within each bin. Charge content is uncertain. AF is omitted at z=0.99.'],
        color_order=COLORS,weights_ns=list(map(str,NS)),weights_em=list(map(str,EM)),preference=prefer,
        side_covariance_H5_3g_FFA=tables.get('v20mixnine',{}).get('side_covariance_H5_3g'),
        side_covariance_H5_FFA=tables.get('v20mixnine',{}).get('side_covariance_H5'),
        side_covariance_exchange=tables.get('v20mixnine',{}).get('side_covariance_exchange'),
        outer_LC_metadata=copy_fields(tables.get(outer_name,{}).get('covariance',{}),('angles','LC','LC_seeds')),
        complete=not missing,provisional=bool(partial),missing=missing,source_H4_differences=alerts,
        available_matched_FFA=sorted(set(mix_mid)|set(mix_side)),available_matched_FAA=sorted(lc),
        hashes=hashes,points=points)
    if corr:
        out.update(joint(corr,Z,tables.get('v20mixnine',{})))
        out['exchange_covariance']={k:corr[k]for k in ('angles','colors','source','covariance','ordering')}
        out['exchange_convention']='For explicit exchange use exactly H5_3g plus v20cmex_nine. Direct v20np5b FFA and FAA are already inclusive.'
    from v20ninepair_joint import build
    out['weighted_three_covariance']=build(out,get)
    return out

def sample_scale(row,c):
    a=row['diagnostics'][c]
    if c=='FFF':return a.get('random_stderr')
    s=a.get('scramble_se',a.get('sem'))
    return s.get('combined')if isinstance(s,dict)else s

def write(partial=False,prefer='matched'):
    d=report(partial,prefer)
    tag='v20nine'+('_direct' if prefer=='direct' else '')+('_progress'if partial else '')
    rows=[]
    for h,x in d['points'].items():
        y=x['Born'];side=x['direct_pair']
        print(h,*[round(y[k],3)for k in ('non_singlet','EM')],'pair shift',round(side['NS_shift'],3),
            'FFA/FAA',x['sources']['FFA'],x['sources']['FAA'],flush=True)
        for norm in ('Born','total'):
            a=x[norm];ref=x['references']
            rows.append(dict(z=h,normalization=norm,**a['stripped'],SU3_nf5_NS=a['non_singlet'],SU3_nf5_EM=a['EM'],
                EM_minus_NS=a['weighted']['S'],FFA_source=x['sources']['FFA'],FAA_source=x['sources']['FAA'],
                FFF_scramble_SE=sample_scale(x,'FFF'),FFA_scramble_SE=sample_scale(x,'FFA'),FAA_scramble_SE=sample_scale(x,'FAA'),
                weighted_three_scramble_SE=x.get('weighted_three_scramble_se'),
                weighted_three_H4_cell_change=(x.get('three_grid_diagnostics')or {}).get('H4_weighted_cell_l1'),
                weighted_three_H4_face_change=(x.get('three_grid_diagnostics')or {}).get('H4_weighted_face_l1'),
                LC_raw_to_primary_NS=(x.get('three_grid_diagnostics')or {}).get('LC_raw_to_primary_NS'),
                LC_joint_three_SE=x.get('central_sampling',x.get('side_sampling',{})).get('weighted_three_se')if prefer=='matched'else None,
                FAf_diagnostic_scale=x['diagnostics']['FAf'].get('diagnostic_scale'),
                FAf_source=x['sources']['FAf'],FAf_H4_weighted_change=x.get('FAf_H4_update',{}).get('weighted_change'),
                pair_H4_weighted_change=x.get('pair_H4_update',{}).get('applied_change'),
                FFA_minus_direct=side['primary_minus_direct']['FFA'],FAA_minus_direct=side['primary_minus_direct']['FAA'],
                FFA_H5_comparison_ratio=side['H5_comparison'].get('FFA',{}).get('ratio'),
                FAA_H5_comparison_ratio=side['H5_comparison'].get('FAA',{}).get('ratio'),
                direct_pair_NS=a['non_singlet']-side['NS_shift'],direct_pair_EM=a['EM']-side['NS_shift'],
                direct_pair_SE=side['sampling'].get('scramble_se',side['sampling'].get('FFA_FAA_scramble_se')),
                AF=ref['AF'][norm]if ref['AF']else None,Fig1708_v7=ref['Fig1708_v7'][norm],
                Fig1708_adjacent_gap=ref['Fig1708_adjacent_gap'],
                Fig1708_flat=ref['Fig1708_flat'][norm],Fig1708_logit=ref['Fig1708_logit'][norm]))
    if not rows:raise ValueError('no complete row')
    path=RES/(tag+'.json');tmp=path.with_suffix('.json.partial')
    tmp.write_text(json.dumps(d,allow_nan=False,indent=1)+'\n',encoding='utf8')
    tmp.replace(path)
    path=RES/(tag+'.csv');tmp=path.with_suffix('.csv.partial')
    with tmp.open('w',newline='',encoding='utf8')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)
    tmp.replace(path)
    if not partial and prefer=='matched':
        from v20ninepair_report import note
        note(d)
    return d
def evaluate(z,normalization='Born',charge_ratio='1/11',direct=False):
    """Open dz NNLO coefficient at one listed point. Read the saved nine-point table."""
    if normalization not in ('Born','total'):raise ValueError('normalization')
    v=float(F(str(z)))
    if v not in Z:raise ValueError('listed points only')
    row=json.loads((RES/'v20nine.json').read_text(encoding='utf8'))['points'][str(v)]
    q=row[normalization]
    return q['non_singlet']+float(F(40,9)*F(str(charge_ratio)))*q['stripped']['S']-(row['direct_pair']['NS_shift']if direct else 0)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--partial',action='store_true',help='write progress only, permit missing side angles')
    p.add_argument('--direct',action='store_true',help='also keep primary pair on v20np5b for all angles')
    a=p.parse_args()
    write(a.partial,'direct'if a.direct else 'matched')
