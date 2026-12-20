"""Solve the two positive radial charts separately from their common face."""
from v20rfmemory import *
def workpath(i,c,g,sec):
    return results.parent/'build'/'v20rfstage'/f'radial_{i}_{c}_{g}_{sec}.json'
def rawjob(i,c,h):
    ctx.cap=15
    I,g,sec,w=list(chosen(i,c))[h]
    path=workpath(i,c,g,sec)
    if path.exists():return
    if fname(i,c).exists():
        d=json.loads(fname(i,c).read_text(encoding='utf8'))
        if 'raw'in d['phases'].get(str((g,sec)),{}):return
    S,D,E=summed(I,g,sec,w,True)
    bad,order=report(S,D,E,True)
    part=dict(I=I,J=g,sector=sec,order=order,terms=len(E),potential=bad)
    part['raw']=memory(D,E,order)
    print('raw',i,c,g,sec,part['raw'].get('-4'),flush=True)
    path.parent.mkdir(exist_ok=True,parents=True)
    write(path,part)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(1240)
    for x in sys.argv[1:]:rawjob(*map(int,x.split('-')))
