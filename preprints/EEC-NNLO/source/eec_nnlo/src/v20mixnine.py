"""Extension of matched FFA to six more angles, all cells independently cached."""
from v20mix import *
import v20mixfour,v20mixinsert,v20mixasym,v20mixqmc,v20mixgg
from v20mixgg_poles import factors,prod
import sys,time,contextlib
ZSET=[.1,.9,.05,.95,.01,.99]
def readpath(p):
    return json.loads(p.read_text(encoding='utf8'))
def save(p,d):
    q=p.with_suffix('.new')
    q.write_text(json.dumps(d,allow_nan=False,separators=(',',':'))+'\n',encoding='utf8')
    q.replace(p)
def grid(z,n):
    az=-1 if z>.8 else 1
    fn=ROOT/f'results/v20mixnine_grid_{z}_{n}.json'
    if fn.exists():return readpath(fn)
    start=time.perf_counter()
    G=v20mixfour.parts(z,n,mapping=3,az=az)
    F=v20mixasym.evaluate(z,n,mapping=3,az=az)
    S=v20mixinsert.parts(z,n,mapping=3,az=az,ordered=True)
    timing=time.perf_counter()-start
    p=G.sum(1)[:,:2]-v20mixfour.prediction(z)
    data=dict(z=z,n=n,az=az,GA=G.tolist(),GFasym=F.tolist(),Sg=S.tolist(),
              pole_delta=p.tolist(),elapsed=timing)
    print('grid',z,n,round(timing,2),p.ravel(),S.sum((0,1)),flush=True)
    save(fn,data)
    return data
def best(z):
    fn=max((ROOT/'results').glob(f'v20ninepure_{z}_gf_*_3_*.json'),key=lambda p:int(p.stem.split('_')[3]))
    return readpath(fn),fn.name

def closed(z,data,GF):
    import sympy as s
    T,T1,Q,Q0,C=factors(z)
    two=2**np.arange(4)
    F=GF[1,2,1:]
    PA=array(data['GA']);pg=PA[0,1,:4]
    asym=array(data['GFasym'])[2,1:]
    soft=np.r_[0,2*prod([1,-.75,.875],[1,-.75,.875],PA[1,2,2:])[:3]]
    exact=[2*T[0],2*F[1]+soft[1]+4/3*(.5*(5*T[1]-4*T1[1])-13*T[0]/12)]
    weighted=[float(s.sympify(v))for v in read('v20mixweighted')['values']][-4:]
    vals=2*prod(C,asym)+prod(Q,pg-prod(C,two*T))-prod(T,C,two*Q)/2+soft+prod(T,weighted)
    vals[2]-=8*np.log(2)*(F[1]-prod(Q0,T1)[1])
    return np.r_[exact,vals[2]],vals[:2]-array(exact),soft

def sample(z,n,seq,seed,mode=27,power=2.5,gm=443,gn=None):
    from scipy.stats import qmc
    gn=n if gn is None else gn
    fn=ROOT/f'results/v20mixnine_r_{z}_{n}_{seed}_{mode}.json'
    cfg=dict(z=z,n=n,seed=seed,mode=mode,power=power,gm=gm,gn=gn)
    obj=readpath(fn)if fn.is_file()else dict(config=cfg,replicas=[])
    assert cfg==obj['config']
    for i in range(len(obj['replicas']),seq):
        start=time.perf_counter()
        d,h=v20mixqmc.one(z,n,seed+i,mode=mode,power=power,charts=[0,1,2,3,4,10,11,7])
        order=[2,1,5,0,3,6,4]
        gen=qmc.Sobol(7,scramble=True,seed=seed+i+1000003)
        raw=np.zeros((5,4));peak=np.zeros(2)
        for j in range(2**max(gn-14,0)):
            x=gen.random(2**min(gn,14))[:,order]
            x[x==0]=2.**-31
            g=remapgg(x,z,gm)
            raw+=g.sum(0)/(1<<gn)
            peak=np.maximum(peak,[np.abs(g[:,:4,3].sum(1)).max(),np.abs(g[:,4,3]).max()])
        row=dict(seed=seed+i,P=d.sum(1).tolist(),P_peaks=h.tolist(),GG=raw.tolist(),
                 GG_peaks=(peak/(1<<gn)).tolist(),elapsed=time.perf_counter()-start)
        obj['replicas'].append(row)
        print(z,n,i,round(row['elapsed'],2),d.sum((0,1)),raw[:4].sum(0),flush=True)
        save(fn,obj)
    return obj
def stats(x):
    return x.mean(0),x.std(0,ddof=1)/np.sqrt(len(x))
@lru_cache(None)
def ijlib(prec=False):
    import ctypes as ct,subprocess
    folder=ROOT/'build/v20mixnine'
    folder.mkdir(exist_ok=True)
    exe=folder/('ijL.dll'if prec else 'ijD.dll')
    src=ROOT/'src/v20mixnine.cpp'
    deps=[src,*[src.with_name(f)for f in ['v20mixgg.cpp','v20mixspin.hpp','v20purespin.hpp']]]
    if not exe.exists()or exe.stat().st_mtime<max(p.stat().st_mtime for p in deps):
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-fno-tree-vectorize','-fno-trapping-math',str(src),'-shared',
                        '-static-libgcc','-static-libstdc++','-o',str(exe)]+(['-DMIXGG_LONG']if prec else []),cwd=folder,check=True)
    dll=ct.CDLL(str(exe))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    dll.ijcut.argtypes=[ct.c_int,dp,dp,ct.c_double,ct.c_int]
    dll.ijcut.restype=None
    return dll
def ijbatch(x,z,mode=7,prec=False):
    data=np.ascontiguousarray(x,dtype=np.float64).reshape(-1,7)
    out=np.zeros((len(data),4))
    ijlib(prec).ijcut(len(data),data,out,z,mode)
    assert np.isfinite(out).all()
    return out
def remapgg(x,z,mode):
    # Keep ij independent. In gamma-i the beta=lambda=0 cut is m<2z.
    # At forward angles put that interval near the centre of the third axis.
    y=x.copy()
    b=1.
    if mode&4096 and z<.5:
        a=1.4*z
        den=1-(1-a)*x[:,3]
        y[:,3]=a*x[:,3]/den
        b=(a/den**2)[:,None,None]
    g=v20mixgg.batch(y,z,power=2,mode=mode&(4093 if mode&8192 else 4095))
    if mode&4096 and z<.5:
        g[:,:4]*=b
        if not mode&8192:g[:,4]=v20mixgg.batch(x,z,power=2,mode=10)[:,4]
    if mode&8192:g[:,4]=ijbatch(x,z)
    return g

def assemble(z,source,n=20,h=26,cv=18):
    g=grid(z,n)
    GF,fg=best(z)
    p=array(GF['parts'])
    GA=array(g['GA']);Sg=array(g['Sg']).sum((0,1))
    poles,err,soft=closed(z,g,p)
    reps=source['replicas']
    P=array([t['P']for t in reps])[:,:,None,:]
    GG=array([t['GG']for t in reps])
    full=GG[:,:4].sum(1)+soft
    full[:,-1]+=GG[:,4,3]
    raw,rs=stats(full)
    controlled=full[:,3]+cv*(full[:,2]-poles[2])
    v,cs=stats(controlled)
    mixed=np.r_[poles,v]
    key=str(z)
    H3=float(read('v20hard')['points'][key]['total'][1])
    ht=read('v20nine_pair')['h4'].get(key)
    if ht and not ht.get('H4'):ht=None
    I=read('v20ninepure_exchange')['points'][key]
    d=report(z,GA,p.sum(1),Sg,P,mixed,np.r_[0,0,0,cs],H3,
             float(ht['H4'][1]) if ht else 0,I['total'][1],I['stderr'][1],n=h)
    if not ht:d['FFA']=None;d['H4']=None
    t=array(d['nu_residual'])+np.r_[0,raw[:3]-poles]
    rerr=np.hypot(d['scramble_se']['P'][:4],np.r_[0,rs[:3]])
    d['diagnostics']=dict(gg_direct=raw.tolist(),gg_direct_se=rs.tolist(),gg_control=cv,
                          grid=n,lint=h,
                          gg_direct_minus_control=float(raw[3]-v),gg_pole_consistency=err.tolist(),
                          raw_poles=t.tolist(),raw_poles_se=rerr.tolist(),
                          h4_grid=ht['best'] if ht else None,
                          h4_last=ht.get('last_cell_change_sum') if ht else None,
                          h4_edge=ht.get('face_change_sum') if ht else None)

    cfg=source['config']
    d['sources']=dict(GF=fg,grid=f'v20mixnine_grid_{z}_{n}.json',
                      samples=f"v20mixnine_r_{z}_{cfg['n']}_{cfg['seed']}_{cfg['mode']}.json",
                      H4='v20nine_pair.json',exchange='v20ninepure_exchange.json')
    return d
def cmp_grid(z,ng,nref=20,gfref=22,cv=18):
    # Exact increment on changing four-body inputs only, using NO fresh real events.
    GF0=array(read(f'v20ninepure_{z}_gf_{gfref}_3_{-1 if z>.8 else 1}')['parts'])
    GF=array(best(z)[0]['parts'])
    new=grid(z,ng);old=grid(z,nref)
    L,L1,L2,S,Q,P,*_=projection(z)
    ga=array(new['GA'])-array(old['GA'])
    s=(array(new['Sg'])-array(old['Sg'])).sum((0,1))
    g0,g1=ga.sum(1)
    pres=addback(ga[1,1])
    G,G0=closed(z,new,GF),closed(z,old,GF0)
    gg=G[2]-G0[2];pole=G[0]-G0[0]
    out=dict(P_AP=pres[-1],GG_soft=gg[-1],GG_control=-cv*pole[-1],negS_g=-s[-1],
             negS_gamma=mul(S,g1)[-1],negPair_q=mul(Q,g0)[-1],negPair_g=mul(P,(GF-GF0)[0].sum(0))[-1])
    return dict(reference=nref,fref=gfref,new=ng,cv=cv,parts=out,total=sum(out.values()),
                absolute_sum=sum(map(abs,out.values())),gg_pole_changes=pole.tolist())
def export(name,z,d):
    f=ROOT/f'results/{name}.json'
    tab=readpath(f)if f.is_file()else dict(scope='C_F^2 C_A at a_s^3, Born-normalized dz, open angles.',
                   warning='Empirical scramble scatter excludes grid bias and rare unsampled tails.',points={})
    tab['points'][str(z)]=d
    save(f,tab)
    print('point',z,d['FFA'],d['scramble_se']['combined'],d['diagnostics']['raw_poles'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='grid':
        for z in (list(map(float,sys.argv[3:])) or ZSET):grid(z,int(sys.argv[2]))
    elif sys.argv[1]=='sample':
        n,k,seed,mode=map(int,sys.argv[2:6])
        for z in (list(map(float,sys.argv[6:]))or ZSET):sample(z,n,k,seed,mode)
    elif sys.argv[1]=='remap':
        n,k,seed=map(int,sys.argv[2:5])
        for z in (list(map(float,sys.argv[5:]))or ZSET):
            sample(z,n,k,seed,123 if z<.5 else 27,gm=7099 if z<.5 else 4027)
    elif sys.argv[1]=='production':
        n,k,seed=map(int,sys.argv[2:5])
        for z in (list(map(float,sys.argv[5:]))or ZSET):
            sample(z,n,k,seed,123 if z<.5 else 59,gm=12731 if z<.5 else 1467)
    elif sys.argv[1]=='process':
        name=sys.argv[2]
        n,k,seed,mode,ng,h=map(int,sys.argv[3:9])
        for z in (list(map(float,sys.argv[9:]))or ZSET):
            source=sample(z,n,k,seed,mode)
            export(name,z,assemble(z,source,n=ng,h=h))
