"""Independent high-precision node checks and all-angle series consistency."""
from v20ab_any import RES,value,evaluate,read,label
from v20ab_anglecheck import primary,secondary,ps_compare
from v20ab_psangles import verify_support
import json,math
def run():
    rows=[]
    for z in (.01,.05,.1,.25,.37,.5,.75,.9,.95,.99):
        a=evaluate(z)
        assert math.isclose(value(z),sum([a['PP'][-1],a['PS'][-1],a['SS'],a['known']]),rel_tol=2e-13)
        assert len(a['pole_error'])==3
        if z==.5:
            d=read(RES/'v20ab_half_check.json')['scaled_node_maxima']
            g=[d[k][0] for k in ('primary','SS','PS')]
            count=134;support='half-angle reference'
        elif z in (.25,.37,.75):
            d=read(RES/f'v20ab_anglecheck_{label(z)}.json')
            g=[d[k][0] for k in ('PP','SS','PS')]
            count=len(d['PS_sample']);support='separate angle checks'
        else:
            indices=[1,5,19,41,75,104,125]
            g=[primary(z)[0],secondary(z)[0],ps_compare(indices,z=z)[0]]
            count=len(indices)
            support=verify_support(z) if z in (.01,.99) else 'results/v20ab_paramproof.json'
        print(z,max(g),flush=True)
        assert max(g)<1.e-8
        rows.append(dict(z=z,PP_charts=36,SS_charts=40,PS_charts=count,PP_error=g[0],SS_error=g[1],PS_error=g[2],
                         largest_abs_pole_change=max(abs(v) for v in a['pole_error']),support=support))
    (RES/'v20ab_general_check.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
