"""Analytic Laurent moments for all PS charts, with at most two radial poles."""
from v20ab_fastps import *
from v20ab_fastmom import matrix,nodes
from v20ab_rrmoment import modes,arb_series
import sys
@lru_cache(None)
def weight(n,g,h,depth):
    if h<0:
        assert g==0
        v=np.zeros((depth+1,n,2))
        v[0,:,0]=matrix(n,1,1)[1,:,0]*nodes(n)
        return v
    if h or g==0:return matrix(n,g,depth)
    with ctx.workdps(80+n):
        old=ctx.cap
        try:
            ctx.cap=depth+3
            nu=arb_series([0,1])
            a=modes(n,g,0,nu)
            return np.array([[[float(c[k+1+l]) for l,c in enumerate(row)] for row in a] for k in range(depth+1)])
        finally:ctx.cap=old

@lru_cache(None)
def atlas():
    return json.loads((ROOT/'results/v20ab_psorders.json').read_text(encoding='utf-8'))

def chart(entry,n,scale=1,power=1,lift=(5,1),embedded=0,z=None,tile=None):
    b=entry['bits']
    poles=[(1 if g else -1) if min(z.values())<0 else 0 for g,z in zip(entry['mass'],entry['orders'])]
    h=sum(p>0 for p in poles)
    depth=h+1 if h else 0
    scal=np.broadcast_to(scale,(4,))
    power=np.broadcast_to(power,(4,))
    nn=np.broadcast_to(n,(4,))
    if tile is None and np.prod(nn)>405000:
        pos=int(np.argmax(nn))
        nblock=int(np.ceil(np.prod(nn)/385000))
        sub=[chart(entry,n,scale,power,lift,embedded,z,(pos,idx)) for idx in np.array_split(np.arange(nn[pos]),nblock)]
        if embedded:return sum(v[0] for v in sub),sum(v[1] for v in sub)
        return sum(sub)
    x=[nodes(int(q)) for q in nn]
    if tile is not None:x[tile[0]]=x[tile[0]][tile[1]]
    den=[a+(1-a)*p for a,p in zip(scal,x)]
    eta=[(u/v)**k for u,v,k in zip(x,den,power)]
    F,L,u=density(b,entry,eta,lift,z)
    phi=np.log(u)
    pref=1
    W=[]
    for i in range(4):
        sh=tuple(len(x[i]) if j==i else 1 for j in range(4))
        g=int(entry['mass'][i]*power[i])
        p=poles[i]
        if p<0:assert not np.any(L[i])
        j=power[i]*scal[i]*eta[i]/den[i]
        if p!=1:j=j/x[i]
        pref=pref*j.reshape(sh)
        phi-=g*np.log(x[i]).reshape(sh)
        w=weight(int(nn[i]),g,p,depth)
        if tile is not None and i==tile[0]:w=w[:,tile[1],:]
        W.append(w)
        L[i]*=power[i]
        F-=L[i]*np.log(x[i]).reshape(sh)
    if embedded:
        actual=tuple(map(len,x))
        val=apply_integral(F,L,pref,W,phi,h,poles,depth,actual)
        tails=[]
        for i,m in enumerate(nn):
            a=np.cos(np.pi*np.outer(np.arange(m)+.5,np.arange(m-embedded))/m)
            P=a@a.T*(2/m)-1/m
            if poles[i]<0:
                xx=nodes(int(m))
                P=P*xx[:,None]/xx[None,:]
            v=list(W)
            if tile is not None and i==tile[0]:
                old=weight(int(nn[i]),int(entry['mass'][i]*power[i]),poles[i],depth)
                v[i]=P[tile[1]]@old
            else:v[i]=P@W[i]
            tails.append(apply_integral(F,L,pref,v,phi,h,poles,depth,actual)-val)
        return val,np.array(tails)
    return apply_integral(F,L,pref,W,phi,h,poles,depth,tuple(map(len,x)))

def apply_integral(F,L,pref,W,phi,h,poles,depth,nn):
    nd=len(W)
    if not h:
        F=F.copy()
        pref=pref.copy()
        for i in range(nd):
            sh=tuple(int(nn[i]) if j==i else 1 for j in range(nd))
            if poles[i]==0:F+=L[i]*(W[i][0,:,1]/W[i][0,:,0]).reshape(sh)
            pref*=W[i][0,:,0].reshape(sh)
        return np.array([0.,0.,0.,np.sum(F*pref)])
    def integrate(a,idx,d):
        inp=[pref*a]
        for r in range(1,d+1):inp.append(inp[-1]*phi/r)
        for i in range(nd):
            res=[]
            for k in range(d+1):
                res.append(sum(np.tensordot(W[i][k-r,:,int(idx==i)],inp[r],axes=1) for r in range(k+1)))
            inp=res
        return np.array(inp)
    out=np.zeros(4)
    out[-depth:]+=integrate(F,-1,depth-1)
    for i in range(nd):
        if not np.any(L[i]):continue
        a=depth-1+int(poles[i]>0)
        out[-a-1:]+=integrate(L[i],i,a)
    return out

def run(n,scale=1,power=1,lift=(5,1),indices=None,verbose=False,path=None):
    t0=time.time()
    rows=[]
    for i,e in enumerate(atlas()):
        if indices is not None and i not in indices:continue
        a=chart(e,n,scale,power,lift)
        assert np.isfinite(a).all(),(i,a)
        row=dict(i=i,series=a.tolist())
        rows.append(row)
        if verbose and i%5==0:print(i,np.sum([r['series'] for r in rows],axis=0),round(time.time()-t0,2),flush=True)
    d=dict(n=n,scale=scale,power=power,lift=lift,charts=rows,coeffs=np.sum([v['series'] for v in rows],axis=0).tolist(),seconds=time.time()-t0)
    if path:path.write_text(json.dumps(d,indent=2)+'\n',encoding='utf-8')
    return d
if __name__=='__main__':
    for s in sys.argv[1:]:
        if not s.isdigit():continue
        mapped='--map' in sys.argv
        n=int(s)
        v=run(n,scale=1.35 if mapped else 1,lift=(max(4,n//3),1),verbose='--verbose' in sys.argv,
              path=ROOT/f'results/v20ab_pssum_{n}{"m" if mapped else ""}.json')
        print(n,v['coeffs'],v['seconds'],flush=True)
