"""Separate finite-cut estimates from replacement by the analytic Z limit."""
from v19a_rate import ROOT,json,np
def run(save=False):
    get=lambda n:json.loads((ROOT/f'results/{n}.json').read_text())
    new=get('v19a');old=get('v18a_repair');d=get('v18a_d')
    assert new['cuts']==old['cuts']==d['cuts']
    assert len(new['values'])==len(old['values'])==12
    a=np.array(new['values'])
    o=np.array(old['values'])[:,:,6:]
    D=120*np.array(d['values'])
    v=get('v17a')
    Z0=v['mean'][-1][1]-184.226756796-116.07039
    s0=np.hypot(v['se'][-1][1],.01772)
    def stat(x):
        return x.mean(0),x.std(0,ddof=1)/np.sqrt(len(x))
    def pack(m,s):return np.stack([m,s],axis=-1).tolist()
    def combine(x,y):
        m,s=stat(x);n,t=stat(y)
        return pack(m+n,np.hypot(s,t))
    R={'cuts':new['cuts'],'Z0':[Z0,s0],'columns':new['columns'],'v19':pack(*stat(a)),'v18':pack(*stat(o)),
       'ABD5_common':combine(a[:,:,2],D),'H_D5_common':combine(a[:,:,0],D),
       'ABD5_common_shell':combine(-np.diff(a[:,:,2]),-np.diff(D)),
       'H_D5_common_shell':combine(-np.diff(a[:,:,0]),-np.diff(D)),
       'Z_common_shell':pack(*stat(-np.diff(a[:,:,1])))}
    # Equal mixture of the two independent sampling campaigns.
    # Avoid weighting by a possibly unstable estimated inverse variance.
    for i,k in [(0,'H'),(2,'AB')]:
        newv=combine(a[:,:,i],D)
        u,x=stat(a[:,:,i]);v,y=stat(o[:,:,i]);d,s=stat(D)
        R[k+'_pooled_D5_common']=pack((u+v)/2+d,np.sqrt((x*x+y*y)/4+s*s))
        R[k+'_v19_minus_v18']=pack(u-v,np.hypot(x,y))
    R['held_elsewhere']=get('v18a_summary')['mixed_only']['held_v7_without_ABD5']
    for item in ['ABD5_common','H_D5_common','AB_pooled_D5_common','H_pooled_D5_common']:
        u,x=R[item][0];w=item.startswith('H')
        R[item+'_mixed']=[R['held_elsewhere']+u+w*Z0,np.hypot(x,w*s0)]
    if save:(ROOT/'results/v19a_report.json').write_text(json.dumps(R,indent=1)+'\n')
    return R
if __name__=='__main__':
    for k,v in run(True).items():
        if k!='columns':print(k,np.round(v,3))
