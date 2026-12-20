"""Summarise the full-colour H4 midpoint grids after precision guards and face reintegration."""
from v20virt_grid import root,np,json
p=root/'results'
def load(fn):return json.loads((p/fn).read_text(encoding='utf8'))
def delta(grids):
    d=np.diff(np.array(grids),axis=0)
    return dict(difference=d.sum(axis=1).tolist(),sum_cell_changes=abs(d).sum(axis=1).tolist(),max_sum_cell_changes=abs(d).sum(axis=1).max(axis=0).tolist())
def assemble(extra=()):
    edges=load('v20virt_pedge.json')['0.5']
    out=[]
    for n,m in [(7,4),(9,5),(11,6),*extra]:
        if n<10:
            name=f'v20virt_pguard_{n}.json'
            data=load(name)
            shifts=edges['grids'][f'v20virt_pg_{n}_{m}.json']['correction']
            updated=np.array(data['cells'])+np.array(shifts)
            diag=dict(quad=sum(len(r['nodal_groups'])*2*m for r in data['audit']),
                      precision_shift=(np.array(data['H4'])-data['before']).tolist())
        else:
            name=f'v20virt_pscan_{n}_{m}.json'
            data=load(name)
            updated=np.array(data['cells_face'])
            checks=[s for r in data['rows']for s in r['audit']]
            diag=dict(quad=sum(r['quad']+r['repair']for r in data['rows']),
                      mixed=sum(r['mixed']for r in data['rows']),
                      extra_checks=sum(r['n']for r in checks),
                      extra_checks_sumabs=np.sum([s['sumabs']for s in checks],axis=0).tolist())
        ct=np.sum(data['ct'],axis=0)
        h=updated.sum(axis=0)-ct
        out.append(dict(source=name,n=n,m=m,original=data['H4'],original_cells=data['cells'],
                        H4=h.tolist(),cells=updated.tolist(),precision=diag))
    v=np.array(out[-1]['H4'])
    f=load('v20virt_faf.json')
    return dict(scope='H4 only. Born a^3 dz at z=1/2. Matched soft/collinear, H3 and H5 separate.',
             z=.5,colors=['FFF','FFA','FAA','FFf','FAf','Fff'],runs=out,
             ct=ct.tolist(),H4=v.tolist(),grid=delta([r['cells']for r in out]),
             original_grid=delta([r['original_cells']for r in out]),face_grid=delta([r['edges']for r in edges['continuum']]),
             flavor_compare=(v[3:]-f['H4']).tolist(),Fff_delta=float(v[5]-f['calibration']['Fff_reference']),
             warning='Grid-to-grid variation is a stability diagnostic, not a rigorous uncertainty or a statistical interval. Use v20virt_faf for the independent finer grid in the last three colours.')
if __name__=='__main__':
    import sys
    data=assemble([tuple(map(int,k.split(',')))for k in sys.argv[1:]])
    for q in data['runs']:print(q['n'],q['H4'])
    print(data['grid'])
    print(data['face_grid'])
    print(data['Fff_delta'])
    (p/'v20virt_psummary.json').write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
