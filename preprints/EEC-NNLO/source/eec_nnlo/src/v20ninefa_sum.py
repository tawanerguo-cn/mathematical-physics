"""Assemble the new side grids without correcting finite parts with pole residuals."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20ninefa import na,np,work,path,load,sides,out,time,json
import gzip,sys


archive=out/'v20ninefa_runs.json.gz'
target=out/'v20nine_FAf.json'
fields=('base','virt','ps','secondary')


def assemble(z,r):
    a=dict(r['base'],PS=r['ps'])
    b={k:na.matrix(r['secondary'][k],k)for k in ('GS','SS')}
    return na.assemble(z,r['virt']['H4'][1],na.arranged(a,b),a['S'])


def report(z,a,coarse,variation,source,**extra):
    drift=max(abs(float(u-a['total']))for _,u in a['log_shift_check'])
    movement=max(variation,drift,abs(a['total']-coarse))
    return dict(z=z,total=a['total'],coarse_total=coarse,
                grid_change=a['total']-coarse,abs_grid_change=abs(a['total']-coarse),
                component_variation=variation,log_shift_variation=drift,
                diagnostic_scale=movement,diagnostic_fraction=movement/abs(a['total']),
                H3=a['H3'],H4=a['H4'],H5=a['H5'],nu_error=a['nu_error'],
                delta_max=float(max(abs(t)for t in a['delta_pole'])),
                source=source,**extra)


def old(z,r):
    tail=r['totals'][-3:]
    delta=max(abs(x-y)for x,y in zip(tail,tail[1:]))
    H4=r['H4_cell_variation']
    return report(z,r['best'],r['totals'][-2],H4+delta,'v20na_three.json',
                  H4_cell_variation=H4,recent_totals=tail,
                  reliability='已公布三点的直接和。取最后三档中最大的相邻变化及四体分区变化。')


def side(z,r):
    lo,hi=r['lo'],r['hi']
    A,B=assemble(z,lo),assemble(z,hi)
    shifts={}
    for key in ('real','soft'):
        for region,s in B[key].items():
            shifts[key+'_'+region]=s[1][3]-A[key][region][1][3]
    cells=np.asarray(hi['virt']['cells'])[:,1]-np.asarray(lo['virt']['cells'])[:,1]
    change=float(sum(abs(cells)))
    edges=r['edges']
    alt=edges['runs'][-1]['change'][1]
    variation=sum(abs(y)for y in shifts.values())+max(change,abs(alt))
    note='侧点用两档直接积分。最大分量变化来自 '+max(shifts,key=lambda t:abs(shifts[t]))+'。'
    if change>max(abs(y)for y in shifts.values()):note='侧点用两档直接积分。四体分区的合计变化较大。'
    if z in (.01,.99):note+='靠近端点，需结合极点余差和分量变化判断。'
    raw=na.read('v20hardff_raw')['points'][str(z)]
    ref=float(raw['H4'])
    diagnostics=[dict(orders=[g['virt']['n'],g['virt']['m']],
                      Fff_minus_independent=g['virt']['H4'][2]-ref,
                      n_quad=sum(h['nfix']for h in g['virt']['checks']))for g in (lo,hi)]
    return report(z,B,A['total'],variation,archive.name,H4_cell_variation=change,
                  H4_alternate_faces_shift=alt,H4_alternate_faces_variation=edges['face_variation'][1],
                  H4_checks=diagnostics,base_grids=[lo['base']['order'],hi['base']['order']],
                  raw_nu3=[a['PG'][1]+a['PP'][1][1]-a['S']['PP'][1][0]-na.getrow(z)['D'][0]
                           for a in r.get('prior',{}).get('base',[])+[lo['base'],hi['base']]],
                  low_nu_error=A['nu_error'],low_delta_max=max(abs(t)for t in A['delta_pole']),
                  PS_grids=[lo['ps']['order'],hi['ps']['order']],
                  H4_change=B['H4']-A['H4'],H5_changes=shifts,
                  secondary_checks={k:hi['secondary'][k]for k in ('GS_pole_error','SS_pole_error','middle_alt_difference')},
                  reliability=note)


def package(record):
    data=record['runs']
    prior=na.read('v20na_three')['rows']
    rows=[old(float(z),r)for z,r in prior.items()]+[side(float(z),r)for z,r in data.items()]
    rows.sort(key=lambda r:r['z'])
    assert [r['z']for r in rows]==[.01,.05,.1,.25,.5,.75,.9,.95,.99]
    return dict(color='FAf',normalization='CF CA TF nf stripped, Born, a^3 dz at mu=Q, a=alpha_s(Q)/(2*pi).',
        scope='Nine fixed open-angle points only. No endpoint distributions. No fitted correction.',
        diagnostics='grid_change 是高档减低档，三处既有角沿用其原装配顺序。侧点的 component_variation 是各实项和软项的绝对变化之和，再加四体六个分区的绝对变化之和与替换减法面的净变化中较大者。'
                    'log_shift_variation 是不更改直接和时把质量调节移至不同参考尺度得到的最大偏移。'
                    'diagnostic_scale 取上述变化的最大绝对值，仅供辨别数值敏感性，不构成误差上界或置信区间。',
        secondary_validation=record['secondary_validation'],rows=rows)


def gather():
    data={}
    for z in sides:
        r={a:{s:load(z,k,s)for s in fields}for a,k in [('lo',0),('hi',1)]}
        r['edges']=load(z,1,'edges')
        for what in ('base','ps','virt','secondary'):
            for j in (2,3,4):
                if path(z,j,what).exists():
                    r.setdefault('prior',{}).setdefault(what,[]).append(r['lo'][what])
                    r['lo'][what]=r['hi'][what]
                    r['hi'][what]=load(z,j,what)
        data[str(z)]=r
    return dict(runs=data,secondary_validation=[load(.25,k,'secondary')for k in (0,1)])


def show():
    for z in sides:
        L=[]
        for k in (0,1):
            if all(path(z,k,s).exists()for s in fields):
                A=assemble(z,{s:load(z,k,s)for s in fields})
                L.append(A)
                print(z,k,A['total'],A['nu_error'],A['log_shift_check'][-1][1],flush=True)
    return


if __name__=='__main__':
    if '--show' in sys.argv:show()
    else:
        if '--pack' in sys.argv:
            data=gather()
            result=package(data)
            archive.write_bytes(gzip.compress(json.dumps(data,allow_nan=False).encode(),mtime=0))
        else:result=package(json.loads(gzip.decompress(archive.read_bytes())))
        for row in result['rows']:
            print(row['z'],row['total'],row['grid_change'],row['diagnostic_fraction'],flush=True)
        target.write_text(json.dumps(result,indent=1,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
