"""Both real SS branches, with half weight for each primary orientation."""
from v20ab_fastss import *
def verify():
    errs=[]
    with ctx.workdps(85):
        for hi in (False,True):
            for b,e in charts(hi):
                M=e['M']
                val=np.array([[.334],[.471],[.525],[.614]])
                a,D,u=integrand(b,e,val,high=hi,lift=(5,1) if hi else None)
                rad=np.prod(val**np.array(M),axis=0)
                psi=(np.sqrt(2)-1)*rad[0]
                X=2*psi/(1+psi)
                old=[X*(1+1/np.sqrt(2))]+[2*p/(1+p) for p in rad[1:]]
                if hi:old[1]=2/(1+rad[1])
                q=np.exp(np.linalg.solve(np.array(M).T,np.log(old)))
                jac=np.prod(q/val[:,0])/np.prod(1+np.array([psi,*rad[1:]]))
                if hi:jac*=rad[1]
                m,f=node('SS','.5',[0,0,*b],M,q)
                t=float(f)*jac
                errs.append((abs(a.item()-t)/(1+abs(t)),hi,b,M,t,a.item()))
    print(max(errs),flush=True)
    return max(errs)
def evaluate(b,e,n,sc,hi,lift,cut=0,z=None):
    nn=[int(i) for i in np.broadcast_to(n,(4,))]
    scale=np.broadcast_to(sc,(4,))
    x=[nodes(m) for m in nn]
    den=[k+(1-k)*v for k,v in zip(scale,x)]
    eta=[a/b for a,b in zip(x,den)]
    F,L,u=integrand(b,e,eta,high=hi,lift=lift if hi else None,angle=z)
    pref=1
    extra=[]
    for i,m in enumerate(nn):
        sh=tuple(m if j==i else 1 for j in range(4))
        w=matrix(m,0,1)[0]
        if not b[1] and e['M'][i]==(0,0,0,1):
            assert not np.any(L[i])
            wt=matrix(m,1,1)[1,:,0]*x[i]
            ratio=0
            plus=True
        else:
            wt=w[:,0]
            ratio=w[:,1]/wt
            plus=False
            F+=L[i]*(ratio-np.log(x[i])).reshape(sh)
        if cut:
            from v20ab_psregular import filter_weights
            v=filter_weights(m,plus,cut)
            extra.append(((v[:,0]/wt-1).reshape(sh),((v[:,1]-ratio*v[:,0])/wt).reshape(sh)))
        pref=pref*(wt*scale[i]/den[i]**2).reshape(sh)
    base=float(np.sum(F*pref))
    if cut:return base,[float(np.sum(pref*(F*a+l*b))) for (a,b),l in zip(extra,L)]
    return base
def total(alt=False,mode='all'):
    t0=time.time()
    rows=[]
    for hi in (False,True):
        for i,(b,e) in enumerate(charts(hi)):
            heavy=hi and i in (6,7,20)
            if mode=='small' and heavy:continue
            if mode=='large' and not heavy:continue
            if heavy:
                n=[22,32,22,30] if not alt else [24,34,23,32]
                sc=[1.15,2.5,1.15,1.8] if not alt else [1.25,2.1,1.35,1.55]
            else:
                n=(20 if hi else 19) if not alt else (22 if hi else 21)
                sc=1.27 if not alt else 1.42
            lift=(5,1) if not alt else (6,2)
            v=evaluate(b,e,n,sc,hi,lift)
            rows.append(dict(high=hi,i=i,bits=b,M=e['M'],n=n,sc=sc,lift=lift if hi else None,value=v))
            if heavy:print(hi,i,v,flush=True)
    return dict(alt=alt,mode=mode,seconds=time.time()-t0,charts=rows,value=sum(v['value'] for v in rows)/2)
def refined():
    rows=[]
    for i in (6,7):
        b,e=list(charts(True))[i]
        for n,sc,li in [([17,24,36,36],[1.2,2.1,1.7,1.6],(4,1)),([18,22,43,32],[1.15,2.25,1.9,1.55],(5,1))]:
            v,d=evaluate(b,e,n,sc,True,li,4)
            rows.append(dict(i=i,n=n,sc=sc,lift=li,value=v,tail=d))
    (ROOT/'results/v20ab_sstotal_refine.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
    return rows
if __name__=='__main__':
    if 'refine' in sys.argv:refined()
    if 'check' in sys.argv:verify()
    for flag in ('main','alt'):
        if flag not in sys.argv:continue
        mode='large' if 'large' in sys.argv else 'small' if 'small' in sys.argv else 'all'
        v=total(flag=='alt',mode)
        print(flag,v['value'],v['seconds'],flush=True)
        (ROOT/f'results/v20ab_sstotal_{flag}_{mode}.json').write_text(json.dumps(v,indent=2)+'\n',encoding='utf-8')
