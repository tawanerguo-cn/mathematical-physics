"""Independent direct two-sector integration of J=6, FFF, bypassing energy IBP."""
from v20jetF13_six import *
from v20jetdbl_general_quad import integrate

def branch(mode):
    col=0
    H,V,order=setup(mode,col)
    rays=audit(H,V,order)
    assert not any(m==0 and v<=0 for q,m,v in rays)
    Z=mzv(6);C=Z.base
    for k,j in enumerate(order[:-1]):
        L=Stage(H,order[k:])
        if k<4:H,C=L.advance(C,Z,False)
        else:H,C=L.connection(),L.boundary(C,Z)
    A=read(f'v20jetF13s_{mode}_{col}_5')
    report=dict(mode=mode,col=col,records=31)
    answer=integrate(H,A,C,Z,j=8,show=True,details=report)
    B=normalise(answer,6)
    report['b']={str(i):str(z) for i,z in B.items()if z}
    path=results/f'v20jetF13_compare_{mode}.json'
    path.write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
    return report

def check():
    path=results/'v20jetF13_compare_0.json'
    if not path.exists():path=results/'v20jetdbl_general_quad0_0.json'
    L=[json.loads(t.read_text(encoding='utf8'))['b']for t in [path,results/'v20jetF13_compare_1.json']]
    V,=[q for q in json.loads((results/'v20jetF13_sum.json').read_text(encoding='utf8'))['rows']
        if q['edges']==[0,1,2]and q['color']==0]
    for i in range(-7,2):
        k=str(i)
        z=sy.expand(sum(sy.sympify(w.get(k,'0'))for w in L)-sy.sympify(V['b'].get(k,'0')))
        print(i,z,flush=True)
        assert not z
if __name__=='__main__':
    for i in sys.argv[1:]:branch(int(i))
    check()
