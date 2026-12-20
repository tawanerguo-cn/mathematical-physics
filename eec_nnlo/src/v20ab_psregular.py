"""Regular PS charts and one-direction Chebyshev tail diagnostics."""
from v20ab_pssum import *
@lru_cache(None)
def filter_weights(n,plus,cut):
    w=weight(n,0,-1 if plus else 0,0)[0]
    if not cut:return w
    # On a plus axis one interpolates xF, so apply the truncation before
    # reinstating x in the pointwise weights.
    c=np.cos(np.pi*np.outer(np.arange(n)+.5,np.arange(n-cut))/n)
    v=w/nodes(n)[:,None] if plus else w
    u=c.T@v/n
    u[1:]*=2
    m=c@u
    return m*nodes(n)[:,None] if plus else m
def regular(e,n,scale=1,power=1,lift=(5,1),cut=4,z=None):
    assert not any(g and min(d.values())<0 for d,g in zip(e['orders'],e['mass']))
    nn=np.broadcast_to(n,(4,))
    sc=np.broadcast_to(scale,(4,))
    ps=np.broadcast_to(power,(4,))
    x=[nodes(int(k)) for k in nn]
    den=[a+(1-a)*u for a,u in zip(sc,x)]
    eta=[(u/v)**p for u,v,p in zip(x,den,ps)]
    F,L,u=density(e['bits'],e,eta,lift,z)
    pref=1
    Ws=[]
    for i,m in enumerate(nn):
        sh=tuple(int(m) if i==j else 1 for j in range(4))
        plus=min(e['orders'][i].values())<0
        if plus:assert not np.any(L[i])
        w=filter_weights(int(m),plus,0)
        q=filter_weights(int(m),plus,cut)
        a=ps[i]*sc[i]/den[i]*eta[i]/x[i]
        pref=pref*(w[:,0]*a).reshape(sh)
        ratio=w[:,1]/w[:,0]
        F+=L[i]*(ps[i]*(ratio-np.log(x[i]))).reshape(sh)
        Ws.append(((q[:,0]/w[:,0]-1).reshape(sh),
                   (ps[i]*(q[:,1]-q[:,0]*ratio)/w[:,0]).reshape(sh)))
    val=float(np.sum(F*pref))
    delta=[float(np.sum((F*wa+v*wb)*pref)) for v,(wa,wb) in zip(L,Ws)]
    return val,delta
def runreg(ids,n=18,mode='scaled',verbose=False):
    t0=time.time()
    rows=[]
    for j in ids:
        e=atlas()[j]
        if mode=='scaled':
            sc=[1.1+.13*(sum(a)-1) for a in e['M']]
            li=(4,1);ps=1
        elif mode=='smooth':
            sc=[1.25+.15*(sum(a)-1) for a in e['M']]
            li=(6,2);ps=1
        elif mode=='square':
            sc=[.74+.1*(sum(a)-1) for a in e['M']]
            li=(3,1);ps=2
        else:raise ValueError(mode)
        v,err=regular(e,n,sc,ps,li)
        rows.append(dict(i=j,n=n,mode=mode,value=v,tail=err))
        if verbose:print(j,round(v,11),[f'{x:.2g}' for x in err],flush=True)
    return dict(charts=rows,seconds=time.time()-t0,value=sum(r['value'] for r in rows))
if __name__=='__main__':
    for s in sys.argv[1:]:
        if s.isdigit():
            n=int(s);mode='smooth' if '--smooth' in sys.argv else 'scaled'
            a=runreg(range(40,134),n,mode,'--verbose' in sys.argv)
            print(n,a['value'],a['seconds'],flush=True)
            (ROOT/f'results/v20ab_psregular_{n}_{mode}.json').write_text(json.dumps(a,indent=2)+'\n',encoding='utf-8')
