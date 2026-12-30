"""Exact scalar dependence of the swapped Z-pole N=1 harmonics."""
import json
from v20rfamix_ang import raw,Q,results
def run():
    R=raw(3,0)
    assert R
    out={0:dict(ratio='1',terms=len(R))}
    for c,m in ((4,Q(0)),(1,Q(-3,2)),(2,Q(1,2))):
        T=raw(3,c)
        if m:assert T.keys()==R.keys() and all(not(v*m-T[k])for k,v in R.items())
        else:assert not T
        out[c]=dict(ratio=str(m),terms=len(T))
    print(out,flush=True)
    (results/'v20rfamix_ratio.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
