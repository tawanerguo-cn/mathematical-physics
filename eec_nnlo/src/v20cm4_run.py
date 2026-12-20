"""Direct invariant C moment of the matched H4, Born denominator."""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_chart import *
from v20virt_grid import root
from v20virt_c import debit
from v20virt_pscan import risk
from v20vvrest_fast import kernel
import json,time,sys
DEST=root/'results'
COLUMNS=['FFF','FFA','FAA','FFf','FAf','Fff']
def save(path,d):
    tmp=path.with_suffix('.new')
    tmp.write_text(json.dumps(d,indent=1,allow_nan=False)+'\n',encoding='utf-8')
    for attempt in range(20):
        try:
            tmp.replace(path)
            break
        except PermissionError:
            if attempt==19:raise
            time.sleep(.12)

def surface(key,n,m,p):
    _,_,_,x,y,_=chart(key)
    out={}
    for kind,go in [('X',x is not None),('Y',y is not None),('O',x is not None and y is not None)]:
        if not go:continue
        U,W=grid(key,n,m,p,kind)
        z=np.zeros(6)
        for i in range(0,len(W),16384):
            sl=slice(i,i+16384)
            z+=W[sl]@face(key,[r[sl]for r in U],kind)
        out[kind]=z.tolist()
    return dict(pieces=out,total=sum(map(np.array,out.values()),np.zeros(6)).tolist())

def cell(key,n,m,p,loc=0):
    U,W=grid(key,n,m,p)
    S,w,ct,jac=body(key,U)
    L=risk(S)
    severe=L<2.e-10
    medium=(L<2.e-5)&~severe
    other=~(medium|severe)
    r=np.empty_like(S)
    for mode,q in [((False,False),other),((False,True),medium),((True,False),severe)]:
        if q.any():r[q]=kernel(*mode)(S[q])
    h=W[:,None]*(r*w[:,None]+ct)
    top=(~np.isfinite(h).all(axis=1))|(np.max(abs(h),axis=1)>1.e3)
    check=top&~severe
    if check.any():
        r[check]=kernel(True)(S[check])
        h=W[:,None]*(r*w[:,None]+ct)
    assert np.isfinite(h).all()
    audit=[]
    for mode,q in [('extended',other),('mixed',medium)]:
        ids=np.flatnonzero(q&~check)
        if len(ids)==0:continue
        ids=np.unique(np.r_[ids[np.argsort(L[ids])[:1+loc]],ids[np.argsort(-np.max(abs(h[ids]),axis=1))[:1+loc]]])
        gap=((kernel(True)(S[ids])-r[ids])*(w*W)[ids,None])
        audit.append(dict(mode=mode,n=len(ids),sumabs=abs(gap).sum(0).tolist(),delta=gap.sum(0).tolist()))
        h[ids]+=gap
    hh=h.reshape(-1,m,6).sum(axis=1)
    low=[]
    for z in U[:4]:
        sel=(z==np.min(z))[::m]
        low.append(dict(first=float(np.min(z)),sum=hh[sel].sum(0).tolist(),
                        absolute=abs(hh[sel]).sum(0).tolist()))
    return dict(hard=len(S),mixed=int(sum(medium)),quad=int(sum(severe)),repair=int(sum(check)),
                low=low,audit=audit,volume=float(6*(W@jac)),unit_C=float(6*(W@w)),
                peak=abs(hh).max(0).tolist(),total=hh.sum(0).tolist())

def run(kind,n,m,exps,tag=''):
    keys=CHARTS
    if tag.startswith('_fuse'):
        keys=tuple((s,j,f) for s,j in ((0,-1),(0,5),(1,5),(2,5)) for f in (0,1))
    name='v20cm4_'+kind+f'_{n}_{m}'+tag+'.json'
    path=DEST/name
    out=dict(kind=kind,n=n,m=m,exps=exps,columns=COLUMNS,cells=[])
    if path.exists():
        out=json.loads(path.read_text(encoding='utf8'))
        assert (out['kind'],out['n'],out['m'],list(out['exps']))==(kind,n,m,list(exps))
    for k in range(len(out['cells']),len(keys)):
        t=time.perf_counter()
        key=keys[k]
        v=(surface if kind=='face' else cell)(key,n,m,exps)
        v.update(key=key,seconds=time.perf_counter()-t)
        print(name,k,key,round(v['seconds'],2),v.get('mixed'),v.get('quad'),np.round(v['total'],4),flush=True)
        out['cells'].append(v)
        save(path,out)
    out.update(total=np.sum([q['total']for q in out['cells']],axis=0).tolist())
    if kind=='body':
        for key in ['hard','mixed','quad','repair','volume']:
            out[key]=sum(v[key]for v in out['cells'])
    print(name,'total',out['total'],flush=True)
    save(path,out)
    return out
if __name__=='__main__':
    for arg in sys.argv[1:]:
        kind,n,m,p,*tag=arg.split(',')
        p=[k if k.isalpha() else float(k)for k in p.split('/')]
        if len(p)==1:p*=4
        assert len(p)==4 and kind in ('body','face')
        run(kind,int(n),int(m),p,*tag)

