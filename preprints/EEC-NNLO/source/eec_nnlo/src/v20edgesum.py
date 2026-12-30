"""Three-body-mass overlap U through b^1 by explicit subtraction of both endpoints."""
from v20edgemaster import *
from v20edgef1 import orders,run as product_log
import v20edgeB, v20edgeG, v20edgeH_exact
def read(label):
    return json.loads((results/('v20'+label+'.json')).read_text(encoding='utf8'))
def lead():
    out={}
    for m in ['base','left','right','C']:
        order=(7,3,0,1)if m=='C'else (1,2,0,7)
        v=integral(m,order,precision=7)
        out[m]=list(map(str,v))
    return out
def assemble(redo=False):
    def add(*arr):return sy.expand(sum(sy.sympify(v)for v in arr))
    rows=lead()if redo else read('edgelead_alt')
    low=read('edgemaster')
    assert set(rows)==set(low['sectors'])
    for m,v in rows.items():
        assert len(v)==8
        assert all(not sy.expand(sy.sympify(x)-sy.sympify(y)) for x,y in zip(v,low['sectors'][m]))
    raw=[add(*a)for a in zip(*rows.values())]
    terms=[product_log(k,show=False,large=True)if redo else read('edgef1_'+k)for k in orders]
    B=add(*(t['b'].get('-1',0)for t in terms))
    assert B==v20edgeB.value()
    raw[6]+=B
    b2=read('edgeB2')['values']
    additions={'regulated_f1':add(*(t['b']['0']for t in terms)),
        'cubic':sy.sympify(b2['cubic']),'weight_slope':sy.sympify(b2['slope']),
        'R_log':v20edgeG.value(),'h1':v20edgeH_exact.value()}
    raw[7]=add(raw[7],*additions.values())
    P=sy.pi;z=sy.zeta(3)
    pre=[8,-24,24+2*P**2,-24-6*P**2+24*z,24+6*P**2-72*z+7*P**4/12]
    assert not any(raw[:3])
    Q={str(i-6):add(*(raw[i-j]*pre[j] for j in range(i-2)))for i in range(3,8)}
    assert all(not add(Q[k],-sy.sympify(v))for k,v in low['b'].items())
    if redo:
        (results/'v20edgelead_alt.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf8')
    return dict(source='I=(7,13,15), pole D03, X=(1,1,0,-2). Explicit s and v analytic subtraction. b=-epsilon.',
        B=str(B),lead=rows,raw=list(map(str,raw)),additions={k:str(v)for k,v in additions.items()},
        b={k:str(v)for k,v in Q.items()},decimal={k:str(sy.N(v,62))for k,v in Q.items()})
if __name__=='__main__':
    import sys
    a=assemble('--redo' in sys.argv)
    print(a['b']);print(a['decimal']['1'])
    (results/'v20edgesum.json').write_text(json.dumps(a,indent=2)+'\n',encoding='utf8')
