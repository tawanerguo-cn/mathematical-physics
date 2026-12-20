"""Single-thread production of 243/335 with resumable, disjoint source groups."""
from v20rb14_Dcache import *
import sys

def group(code,work='run'):
    stream=work in ('stream','refine')
    refine=work=='refine'
    quick=work.startswith('fast_')
    if quick:work=work[5:]
    shape,subset=code.split('_')
    T=[(i,e,[r for r in s if str(r[0])in subset])for i,e,s in data_extra((int(shape),))]
    if work=='early':
        from v20rb14_Dgraph import early_graph
        save(code,T,early_graph)
        return
    if work in ('make_dag','run_dag','probe_dag'):
        from v20rb14_Dgraph import prepare_graph
        save(code,T,prepare_graph)
        work=work[:-4]
    if work in ('make','run','probe'):
        save(code,T)
        if work=='make':return
    part='DnodesFast' if quick else 'Dnodes'
    cache=root/f'build/v20rb14/{part}_{code}'
    cache.mkdir(exist_ok=True,parents=True)
    def stable(h,tab,N,angles=('0.5',),shift=None):
        special=refine and N==256 and shift is None
        if special:shift='1e-24'
        hs=h.real.mid().str(32,radius=False)+'_'+h.imag.mid().str(32,radius=False)
        path=cache/f'{N}_{hs}_{str(shift)}.json'
        if path.is_file():
            ctx.prec=1024
            values=json.loads(path.read_text(encoding='utf8'))
            return {(int(shape),c):{z:C(r,i)for z,(r,i) in row.items()}for c,row in values.items()}
        if stream:
            from v20rb14_Dlow import at_point
            V=at_point(h,code,N,angles,shift,reg='1e-22'if special else None)
        else:
            V=(fast if quick else transferD)(h,tab,N,angles,shift,False)
        assert all(v.is_finite() for row in V.values()for v in row.values())
        values={c:{z:[v.real.mid().str(78,radius=False),v.imag.mid().str(78,radius=False)]for z,v in row.items()}for (i,c),row in V.items()}
        part=path.with_suffix('.part')
        part.write_text(json.dumps(values,indent=1)+'\n',encoding='utf8')
        part.replace(path)
        return V
    checks=((224,'1e-11'),(278,'1e-16'))
    cfg=((8,'.0023',256 if refine else 224),(10,'.0015',278))
    if work=='probe':
        tab=cached(code)
        h=C('1.043')
        ref=evaluate(collect(T),h-1,154)
        for n,shift in checks:
            st=time.monotonic()
            V=stable(h,tab,n,('0.5','M1'),shift)
            for k,r in V.items():print(k,r['0.5'].str(18),(r['M1']/ref[k][1]-1).str(12),time.monotonic()-st,flush=True)
        return
    label=code+'_refined' if refine else code
    out=run(T,lambda t:None if stream else cached(code),stable,label,configs=cfg,checks=checks,prefix='v20rb14')
    if refine:
        out['outer_shifts']=[dict(delta='1e-24',reg='1e-22'),dict(delta='1e-23',reg='1e-21')]
        (root/f'results/v20rb14_{label}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

def join(shape,groups,refined=False):
    i,e,s=data_extra((shape,))[0]
    suffix='_refined'if refined else''
    docs=[json.loads((root/f'results/v20rb14_{shape}_{c}{suffix}.json').read_text(encoding='utf8'))for c in groups]
    data=docs[0]
    for w in docs[1:]:
        assert data['masks']==w['masks'] and data['settings']==w['settings']
        assert data.get('outer_shifts')==w.get('outer_shifts')
        data['records']+=w['records']
        for g in data['scaled_shift']:data['scaled_shift'][g]=max(data['scaled_shift'][g],w['scaled_shift'][g])
        for t,r in zip(data['M1_checks_b043'],w['M1_checks_b043']):t['M1_relative'].update(r['M1_relative'])
        for key,v in w['shapes'].items():data['shapes'][key]['0.5'].update(v['0.5'])
        assert not set(data['values']['0.5'])&set(w['values']['0.5'])
        data['values']['0.5'].update(w['values']['0.5'])
    assert len(s)==data['records']
    assert max(data['scaled_shift'].values())<1.e-10
    data['groups']=groups
    data['group_files']=[f'v20rb14_{shape}_{g}{suffix}.json'for g in groups]
    (root/f'results/v20rb14_{shape}.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    from v20rfseven_guard import keep,install
    if keep is None:install(980)
    if sys.argv[1]in ('join','join_refined'):join(int(sys.argv[2]),sys.argv[3:],sys.argv[1]=='join_refined')
    else:
        for name in sys.argv[2:]:group(name,sys.argv[1])

