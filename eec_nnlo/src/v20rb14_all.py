"""Adapter for the complete 243/335 angular families, reusing the symbolic subgroups."""
import json
from v20rb14_Dcache import root,save
from v20rb14_Dlow import at_point

def compile_groups(T):
    (shape,mask,records),=T
    obj=json.loads((root/f'results/v20rb14_{shape}.json').read_text(encoding='utf8'))
    assert shape in (243,335) and obj['masks']==[list(mask)] and obj['records']==len(records)
    groups=obj['groups']
    runs=[]
    for g in groups:
        filtered=[r for r in records if str(r[0])in g]
        name=f'{shape}_{g}'
        if not (root/f'build/v20rb14/{name}.gz').is_file():
            from v20rb14_Dgraph import prepare_graph,early_graph,build
            from v20rfseven_guard import install,keep
            import subprocess,sys
            if keep is None:install(980)
            if not (build/'dag.exe').is_file():
                subprocess.run([sys.executable,root/'src/v20rb14_Dlow.py','compiler'],check=True)
            make=prepare_graph if name=='335_0'else early_graph
            save(name,[(shape,mask,filtered)],make)
        runs.append(name)
    assert sorted(''.join(groups))==sorted(set(str(c)for c,*_ in records))
    return runs

def transfer_groups(h,runs,N,angles=('0.5',),shift=None):
    # Off-centre continuations also magnify the error in the half-point seed.
    # The original N remains the reference order passed by the ledger driver.
    if not set(angles)<={'0.5','M1'}:N+=170
    out={}
    for part in runs:
        v=at_point(h,part,N,angles,shift)
        assert not set(out)&set(v)
        out.update(v)
    return out

