"""Resolve the angular hierarchy in the PS ratio directions and check the remapped sums."""
from v20ab_any import *
from v20ab_psangles import setup
from v20ab_pssum import atlas,chart
from v20ab_psregular import regular
from v20ab_sstotal import evaluate,charts
import v20ab_ppadapt as ppad
def correction(z,part,stage):
    return RES/f'v20ab_refine_{label(z)}_{part}_{stage}.json'
def adjust(z,e,radial,row,stage):
    # M=(1-z)w+zv. A large angular ratio affects any radial ray with
    # unequal w,v powers, including ones also carrying lambda or t.
    n=[];sc=[];ps=[]
    for i,m in enumerate(e['M']):
        narrow=((z<.5 and m[0]>m[1] and not e['bits'][0])
                 or (z>.5 and m[1]>m[0] and not e['bits'][1]))
        if stage>=2:
            wm=(1-e['bits'][0])*m[0];vm=(1-e['bits'][1])*m[1]
            narrow=(z<.5 and wm>vm) or (z>.5 and vm>wm)
        ratio=max(z/(1-z),(1-z)/z) if narrow else 1.
        v=(1.38 if radial else 1.32)+.06*(sum(m)-1)
        p=1
        if ratio>1:
            if ratio>=15:
                p=2;v=ratio**.25
            else:v=1.45*math.sqrt(ratio)
        if row is None:
            k=16 if radial else 13
            if min(e['orders'][i].values())<0:k+=4
            if ratio>1:k+=6
            if z>.95 and sum(m)>1:k+=2
        else:
            tail=abs(row['tail'][i])
            norm=max(1,1e-2/min(z,1-z)**2)
            log=math.log10(max(1e-14,tail/norm))
            k=int(round(max(row['n'][i]-(1 if stage==1 else 0),row['n'][i]+3+2.4*(log+6))))
            k=min(38,k)
            if ratio>1:k=max(k,23 if radial else 19)
            if stage>=2:
                v=v*(1.12 if ratio==1 else .92)
                if ratio>1 and p==2:
                    v=1.25*math.sqrt(ratio);p=1
                if z>.96 and radial and m[3] and not narrow:v*=2.25
                if z<.04 and radial and m[0]==m[1]==1:v*=1.6
        n.append(k);sc.append(v);ps.append(p)
    # Keep one contraction below the workstation memory target.
    while math.prod(n)>440000:
        j=int(np.argmin([abs(row['tail'][i]) if n[i]>17 else 1e200 for i in range(4)]))
        n[j]-=1
    return n,sc,ps
def ps(z,stage,dest,radial,threshold=None):
    st=time.time()
    indices=range(40) if radial else range(40,134)
    orig={}
    if stage>=1:
        orig={r['i']:r for r in getps(z,radial,stage-1)}
    data=[]
    for j in indices:
        e=atlas()[j]
        row=orig.get(j)
        if row is not None:
            d=max(abs(x) for x in row['tail'])
            if threshold is not None and d<threshold:continue
        n,sc,p=adjust(z,e,radial,row,stage)
        li=None if radial else ((4,1) if stage%2==0 else (5,1))
        if radial:
            v,delta=chart(e,n,sc,p,li,embedded=4,z=z)
            tail=delta[:,-1].tolist()
        else:
            f,tail=regular(e,n,sc,p,li,cut=4,z=z)
            v=np.array([0.,0.,0.,f])
        assert np.isfinite(v).all() and np.isfinite(tail).all(),(z,j,n)
        data.append(dict(i=j,n=n,scale=sc,power=p,lift=li,series=v.tolist(),tail=tail))
    result=dict(z=z,stage=stage,radial=radial,charts=data,seconds=time.time()-st)
    dest.write_text(json.dumps(result,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
    print(z,'PS',stage,radial,len(data),round(result['seconds'],2),flush=True)
    return result
def getps(z,radial,stage):
    tag='r' if radial else 'g'
    baseline=path(z,0,tag)
    d=read(baseline)['charts']
    for i in range(1,stage+1):
        q=correction(z,'ps'+tag,i)
        if q.exists():
            for r in read(q)['charts']:
                d[r['i']-(0 if radial else 40)]=r
    return d
def rerun(z,stage=1,threshold_r=None,threshold_g=None):
    for radial,tag,tol in [(True,'r',threshold_r),(False,'g',threshold_g)]:
        if tol is None:continue
        dest=correction(z,'ps'+tag,stage) if stage else path(z,0,tag)
        if not dest.exists():ps(z,stage,dest,radial,tol)
def ss(z,threshold=1e-7):
    dest=correction(z,'ss',1)
    if dest.exists():return read(dest)
    out=[]
    st=time.time()
    for row in read(ssfile(z,0))['charts']:
        he=row['high'];j=row['i'];sc=row['sc']
        b,e=list(charts(he))[j]
        if max(abs(x) for x in row['tail'])<threshold:continue
        n=[int(k+min(16,max(1,round(2.25*math.log10(max(1.,abs(y)/threshold))+3)))) for k,y in zip(row['n'],row['tail'])]
        sc=[a*1.14 for a in sc]
        v,d=evaluate(b,e,n,sc,he,(5,1),cut=4,z=z)
        out.append(dict(high=he,i=j,n=n,sc=sc,value=v/2,tail=[x/2 for x in d]))
    v=dict(charts=out,seconds=time.time()-st)
    dest.write_text(json.dumps(v,separators=(',',':'),allow_nan=False)+'\n',encoding='utf-8')
    print(z,'SS',len(out),v['seconds'],flush=True)
    return v
def combo(z,stage=2):
    if z==.5:return components(z)
    init=components(z)
    v=init.copy()
    for i in range(1,stage+1):
        file=ppad.path(z,i)
        if file.exists():v['PP']=[0.,*read(file)['coeffs']]
    rg=getps(z,True,stage)+getps(z,False,stage)
    v['PS']=[math.fsum(r['series'][i] for r in rg) for i in range(4)]
    d=read(ssfile(z,0))['charts']
    for i in range(1,stage+1):
        file=correction(z,'ss',i)
        if file.exists():
            for r in read(file)['charts']:d[r['i']+(14 if r['high'] else 0)]=r
    v['SS']=math.fsum(r['value'] for r in d)
    v['real']=[a+b for a,b in zip(v['PP'][1:],v['PS'])]
    v['real'][-1]+=v['SS']
    v['FFf']=v['real'][-1]+v['known']
    v['pole_error']=[a-b for a,b in zip(v['real'],v['expected'])]
    v['PS_embedded_abs_sum']=math.fsum(abs(x) for u in rg for x in u['tail'])
    v['SS_embedded_abs_sum']=math.fsum(abs(x) for u in d for x in u['tail'])
    v['initial']=init['FFf'];v['delta_initial']=v['FFf']-init['FFf']
    v['stage']=stage
    return v
