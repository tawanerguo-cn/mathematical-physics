"""Independent choice of variables for the entire 01_13 FFF numerator."""
from v20rfbeam_extra_leaf import (orientation,split,Chart,ratio,make_input,
            paths,check,install,run,archive,s,json,results)
def test(c=0):
    W=orientation(split()[1])['01_13'][c]
    chart=Chart((0,1),(13,))
    D,E,var=chart.lean(chart.expression(make_input(W)))
    D,E=ratio(D,E,var,0,7)
    D,E=ratio(D,E,var,2,0)
    order=(7,0,4,3,1,8)
    assert order in [u[1]for u in paths(D,var)]
    cert=check(D,E,order)
    assert not cert['bad']
    value=run(D,E,order,show=True,limit=6,cutoff=720000)
    target=archive()['01_13_'+str(c)]
    for j in range(-7,1):
        a=s.sympify(value.get(str(j),'0'))
        b=s.sympify(target['b'].get(str(j),'0'))
        assert not s.expand(a-b),(j,s.expand(a-b))
    obj=dict(group='01_13_'+str(c),sha256=target['sha256'],order=order,
             scope='Unsplit original Schwinger numerator in two consecutive ratio coordinates.',
             audit=cert,terms=len(E),b=value,matched=list(range(-7,1)))
    (results/'v20rfbeam_scale_check.json').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
    print(obj)
if __name__=='__main__':
    install()
    test()

