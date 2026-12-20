"""Lower-order independent checks of the finite projective moment library."""
import v20rfseven_guard as mem
if __name__=='__main__':mem.install(930)
import json,contextlib,io,time
from v20rpair_dlog import load,integrate,project,s,results
from v20rpair_proj import parse,work,small,norm
def checks():
    stats={}
    for n,c,sev in [(2,3,0),(2,3,1),(2,6,0)]:
        src=load(n,'raw').get((c,bool(sev)),{})
        if not src:continue
        with contextlib.redirect_stdout(None):y=integrate(n,src,sev)
        old=json.loads((results/f'v20rpair_{n}_part{c}_{sev}.json').read_text())
        checks=[s.expand(v-s.sympify(old[str(k)]))for k,v in y.items()]
        assert not any(checks),checks
        stats[f'python_{n}_{c}_{sev}']=dict(input=len(src),matched=len(checks))
    for n,c in [(2,0),(2,2),(3,3)]:
        T=work(n,c)
        for sev,W in enumerate(parse(n,T)):
            if not W:continue
            with contextlib.redirect_stdout(None):
                y=small(sev).contract(W)
            p=norm(n,sev,{k-3:v for k,v in y.items()if k>=-3})
            old=json.loads((results/f'v20rpair_{n}_schur_part{c}_{sev}.json').read_text())
            checks=[s.expand(v-s.sympify(old[str(k)]))for k,v in p.items()]
            assert not any(checks),checks
            stats[f'compiled_{n}_{c}_{sev}']=dict(terminal=len(W),matched=len(checks))
    return stats
if __name__=='__main__':
    q=checks()
    print(q)
    (results/'v20rpair_proj_tests.json').write_text(json.dumps(q,indent=2)+'\n',encoding='utf8')
