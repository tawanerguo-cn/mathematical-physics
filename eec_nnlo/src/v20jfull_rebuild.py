"""Recompute the full-mass results in a separate, resumable output directory."""
import json,sys
from pathlib import Path
import v20jfull_solve as base
import v20jfull_split as split
import v20jfull_pack as pack
import v20jfull_face as face
import v20jfull_linearjob as linear
import v20jfull_energy as energy
import v20jfull_identity as identity
import v20jfull_geometry as geometry
import v20jfull_audit as audit
import v20jfull_result as result
def configure():
    source=Path(result.results).resolve()
    dest=source.parent/'build'/'v20jfull_rebuild'
    dest.mkdir(parents=True,exist_ok=True)
    for name,module in tuple(sys.modules.items()):
        if not name.startswith('v20jfull'):continue
        for field,v in tuple(vars(module).items()):
            if isinstance(v,Path):
                if v.resolve()==source:setattr(module,field,dest)
                elif v.parent.resolve()==source and v.name.startswith('v20jfull'):
                    setattr(module,field,dest/v.name)
    return source,dest
def save(dest,name,rec):
    (dest/('v20jfull_'+name+'.json')).write_text(json.dumps(rec,indent=1)+'\n',encoding='utf8')
def run():
    source,out=configure()
    print('Output',out,flush=True)
    base.run()
    split.twos(path=out/'v20jfull_signed.json')
    pack.runbox()
    pack.runtri()
    face.runner()
    linear.run_all()
    energy.job()
    info=audit.check_low()
    info['cross']=audit.check_alternatives()
    info['analytic_regulator']=audit.check_face()
    save(out,'audit',info)
    save(out,'geometry',dict(points=geometry.geom(),energy=geometry.energy()))
    save(out,'identity',identity.prove())
    m=result.main()
    original=source/'v20jfull.json'
    if original.exists():
        d=json.loads(original.read_text(encoding='utf8'))
        for key,c in m['colors'].items():
            assert c['total']['epsilon']==d['colors'][key]['total']['epsilon']
        print('PASS. Three full-mass totals reproduced through epsilon^1.')
if __name__=='__main__':run()
