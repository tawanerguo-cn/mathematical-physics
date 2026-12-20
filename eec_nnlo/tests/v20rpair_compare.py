"""Alternative weak-current singlet calculation without Schur expansion or compiled shifts."""
import json,sympy as s
from v20rpair import rows,results
from v20rpair_euler import inputs
from v20rpair_compact import post
def direct(n=3,c=6):
    T=rows(n,col=c,progress=True)
    delta={}
    for (i,sev),R in T.items():
        if not R:continue
        v=post(n,c,sev,inputs(R,3-int(sev)),verify=True)
        path=results/f'v20rpair_{n}_schur_part{c}_{int(sev)}.json'
        reference=json.loads(path.read_text(encoding='utf8'))
        diff={k:s.expand(x-s.sympify(reference[str(k)]))for k,x in v.items()}
        delta[int(sev)]={k:str(z)for k,z in diff.items()}
        assert not any(diff.values()),diff
    assert delta
    print('original sectors vs Schur',n,c,delta)
    return delta
if __name__=='__main__':direct()
