"""Check the connection, endpoint choices, and the complete soft companion."""
import json
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
from v20sing_gsolve import C,R,ctx,anchor,load,root
from v20four_anchor import evaluate,parse
from v20sing_hermite import reduce_k, Q
D=root/'results'

def read(stem):return json.loads((D/('v20sing_'+stem+'.json')).read_text(encoding='utf-8'))
def midpoint(x):return Decimal(x.strip('[]').split()[0])
def connection(label):
    ctx.dps=83;ctx.cap=68;z=R(1)/2;k=R(2)/5
    data=load(label)
    h=R('1e-11')
    x=anchor(data,k,z)
    y=anchor(data,k+h,z)
    w=anchor(data,k-h,z)
    fac={u:evaluate(parse(u).num.derivative(1),k,z)/evaluate(parse(u).num,k,z)for u in data['connection_polys']}
    err=max(float(abs((y[i]-w[i])/(2*h)-sum(s*x[j]*fac[p]for j,p,s in row)).upper())for i,row in enumerate(data['matrix']))
    print('connection',label,err,flush=True)
    assert err<1e-12
    return err
def summary():
    getcontext().prec=45
    q=dict()
    for z,s,c in [('0.5','1_2_72_1','1_2_68_-1'),('0.37','37_100_76_1','37_100_52_1')]:
        rows=[read('g_'+s),read('g_cross_'+c)]
        direct=max((x for x in read('gdirect')if x['z']==float(z)),key=lambda x:x['n'])
        x,y=[midpoint(a['real'])for a in rows]
        U=read('all')['points'][z]
        raw=read('rr_high')['points'][z]['five']
        a=np.array(U['four']['per_seed'])
        rest=a[:,:5].sum(1)
        g_mc=a[:,5:7].sum(1)
        err=max(abs(float(t)-p)for t,p in zip([x,y],direct['values']))
        assert err<5.e-8
        info=dict(same=str(x),cross=str(y),GP=str(x+y),
                  gauss92=direct['values'],max_gauss92_absdiff=err,
                  MC_GP=g_mc.mean(),MC_GP_se=g_mc.std(ddof=1)/len(g_mc)**.5,
                  S_with_GPL_GP=sum(U['vv'].values())+float(x+y)+raw['total']+rest.mean(),
                  S_stat_se=float(np.hypot(raw['se'],rest.std(ddof=1)/len(rest)**.5)),
                  inputs=[s,c])
        if z=='0.5':
            ref=[read('g_1_2_88_-1'),read('g_cross_1_2_44_1')]
            info['opposite_path_absdiff']=[str(abs(t-midpoint(p['real']))) for t,p in zip([x,y],ref)]
        q[z]=info
        print(z,info,flush=True)
    return q
if __name__=='__main__':
    import sys
    cc={l:connection(l)for l in ['g','cross_g']} if '--resume' not in sys.argv else read('gconn')
    (D/'v20sing_gconn.json').write_text(json.dumps(cc,indent=1)+'\n',encoding='utf-8')
    out={'connection':cc,'values':summary(),'scope':'S with only G_P replaced by the weight-five GPL. Statistics of the residual B,F,RR are unchanged, no fitting.'}
    (D/'v20sing_gsummary.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
