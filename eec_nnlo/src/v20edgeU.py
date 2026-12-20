"""One U pole, external J7. The s=0 edge is integrable in four dimensions."""
from v20edgemaster import *
def get(show=False):
    vals={}
    for m in ['base','left','right','C']:
        Q0=integral(m,show=show,j7=True)
        if show:print(m,Q0,flush=True)
        vals[m]=Q0
    raw=addv0(vals.values())
    assert not any(raw[:4])
    P=sy.pi
    out={-2:8*raw[4],-1:8*raw[5]-24*raw[4],0:8*raw[6]-24*raw[5]+(24+2*P**2)*raw[4]}
    return dict(scope='J=(7,), I=(7,13,15), D=(0,-1,0,0,0), X=(0,1,0,1)',
        b={str(i):str(sy.expand(t)) for i,t in out.items()},
        terms={m:list(map(str,v))for m,v in vals.items()})
if __name__=='__main__':
    H=get(True);print(H)
    (results/'v20edgeU.json').write_text(json.dumps(H,indent=2)+'\n',encoding='utf8')
