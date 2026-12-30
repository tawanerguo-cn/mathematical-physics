"""PP angular sums with actual radial valuations and individual axis controls."""
from v20ab_any import RES,read,label
from v20ab_pptensor import density
from v20ab_pssum import apply_integral,weight,nodes
import numpy as np,json,sys,time,math
def single(z,e,n,sc,cut=4):
    n=np.broadcast_to(n,(3,));sc=np.broadcast_to(sc,(3,))
    x=[nodes(int(t)) for t in n]
    den=[a+(1-a)*b for a,b in zip(sc,x)]
    eta=[a/b for a,b in zip(x,den)]
    u,F,L=density(e['kind'],e['bits'],e,eta,z)
    u=u.reshape(n);F=F.reshape(n);L=[v.reshape(n) for v in L]
    poles=[int(g>0 and min(v[i] for v in e['orders'].values())<0) for i,g in enumerate(e['mass'])]
    h=sum(poles);depth=h+1 if h else 0
    phi=np.log(u)
    pref=1;Ws=[]
    for i in range(3):
        sh=tuple(n[i] if i==j else 1 for j in range(3))
        g=e['mass'][i]
        pref=pref*(sc[i]/den[i]**2*x[i]**poles[i]).reshape(sh)
        phi-=g*np.log(x[i]).reshape(sh)
        Ws.append(weight(int(n[i]),g,poles[i],depth))
        F-=L[i]*np.log(x[i]).reshape(sh)
    val=apply_integral(F,L,pref,Ws,phi,h,poles,depth,n)
    errors=[]
    for i,m in enumerate(n):
        a=np.cos(np.pi*np.outer(np.arange(m)+.5,np.arange(m-cut))/m)
        P=a@a.T*(2/m)-1/m
        W=list(Ws);W[i]=P@Ws[i]
        errors.append((apply_integral(F,L,pref,W,phi,h,poles,depth,n)-val).tolist())
    return dict(series=val.tolist(),tail=errors,n=n.tolist(),scale=sc.tolist())
def spec(z,e):
    n=[];sc=[]
    for a,b,c in e['M']:
        v=1.22;s=24
        if c==1 and not e['bits'][2] and not a and not b and (e['kind']=='PP' or z<=.05):
            v=min(20.,1.43/math.sqrt(z))
            s=30+round(-4*math.log(z))
        if a==1 and z>.7:
            v=1.1/(1-z)**.37;s=27+round(-3*math.log(1-z))
        if b and e['bits'][1] and a==0 and z>.8:
            v=1/(1-z)**.36;s=30
        if c==1 and not e['bits'][2] and z>.9 and e['kind']!='PP':s+=6
        n.append(s);sc.append(v)
    return n,sc
def path(z,stage):return RES/f'v20ab_PPadapt_{label(z)}_{stage}.json'
def run(z,stage=1):
    st=time.time()
    rows=[]
    if stage>1:
        old=read(path(z,stage-1))['charts']
    for i,e in enumerate(read(RES/'v20ab_pporders.json')):
        if stage==1:n,sc=spec(z,e)
        else:
            p=old[i];err=np.max(np.abs(p['tail']),axis=1)
            if max(err)<1e-9:
                rows.append(p);continue
            n=[int(min(95,k+max(0,round(3.3*math.log10(max(1,w/1.e-11)))))) for k,w in zip(p['n'],err)]
            sc=[min(21.,v*(1.2 if h>1e-9 else 1.)) for v,h in zip(p['scale'],err)]
        r=single(z,e,n,sc)
        rows.append(dict(i=i,**r))
    values=[math.fsum(r['series'][j] for r in rows) for j in range(4)]
    d=dict(z=z,stage=stage,charts=rows,coeffs=values,seconds=time.time()-st)
    path(z,stage).write_text(json.dumps(d,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
    print(z,stage,values,round(d['seconds'],2),flush=True)
    return d
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg.startswith('-'):continue
        z=float(arg)
        run(z)
        if '--refine' in sys.argv:run(z,2)
