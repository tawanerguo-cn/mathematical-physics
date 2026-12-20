"""Archived exchange estimator prior to adding the v20cmex endpoint terms.

Do not use its mean as the final exchange. Combine through v20cmex_nine.
"""
import v20rfseven_guard as guard
if __name__=='__main__':guard.install(930)
from v20ninepure import WORK,DST,ROOT,NINE,ANGLES,json,stage,get,put,np,qmc,time,sys,subprocess,lru_cache
import v20ident_build as ib
import v20ident_transfer as it
import v20ident as ide
from v20ninepure_quad import guarded,quadruple
AREA=WORK/'exchange'
ib.area=it.area=AREA
it.libpath=AREA/'v20ident_transfer.dll'
@lru_cache(None)
def setup():
    AREA.mkdir(exist_ok=True,parents=True)
    header=AREA/'v20ident_data.hpp'
    source=ROOT/'src/v20ident.cpp'
    if not header.exists():header.write_text(ib.header(),encoding='utf8')
    for mode in (False,True):
        target=ib.dll(mode)
        if target.exists()and target.stat().st_mtime>=max(header.stat().st_mtime,source.stat().st_mtime):
            continue
        subprocess.run(['g++','-O3','-std=c++17','-fno-math-errno','-shared',
                        '-mstackrealign'if mode else'-march=native','-static',
                        '-DWIDE'if mode else'-DFAST','-I'+str(AREA),str(source),'-o',str(target)],
                       cwd=AREA,check=True)
def transfer(z,n,mode):
    def calc():
        setup()
        W=it.moments(z,n,power=4)
        T=it.hard(z,max(36,n),power=4)
        d,e=it.matching(W,T,mode)
        return dict(n=n,mode=mode,moments=W.tolist(),tree=T.tolist(),H4=d.tolist(),H3=e.tolist())
    return stage(z,f'xt_{n}_{mode}',calc)
def replica(z,b,seed,mode):
    def calc():
        setup()
        rng=qmc.Sobol(8,scramble=True,seed=seed)
        count=1<<b
        Y=np.empty((count,3))
        step=1<<min(11,b)
        out=[];ledger=[]
        for j in range(0,count,step):
            x=rng.random(step)
            x[x==0]=2**-31
            h=guarded(x,z,mode,ledger,corrected=False)
            Y[j:j+step]=h
            i=np.argmax(abs(h[:,0]))
            out.append((abs(h[i,0]),x[i].tolist(),h[i].tolist()))
        _,node,value=max(out)
        wide=quadruple(np.array([node]),z,mode,corrected=False)[0]
        sub=[Y[:1<<i].mean(0,dtype=np.longdouble).astype(float).tolist()for i in range(b-2,b+1)]
        return dict(mode=mode,power=b,seed=seed,partial=sub,
                    tail_node=node,tail=value,quad_tail=wide.tolist(),quad_replay=ledger,peak=abs(Y).max(0).tolist())
    return stage(z,f'xr_{mode}_{b}_{seed}',calc)
LEVELS=((11,4,35021,14),(14,6,40621,20),(16,8,49077,24))
def evaluate(z,settings,mode=140):
    b,n,seed,m=settings
    def calc():
        H=transfer(z,m,mode)
        vals=[replica(z,b,seed+j,mode)for j in range(n)]
        X=np.array([r['partial']for r in vals])
        t=np.array(H['H4'])+H['H3']
        a=X.mean(0)+t
        er=X.std(0,ddof=1)/n**.5
        print('exchange',z,b,n,a[-1],er[-1],flush=True)
        return dict(settings=list(settings),mode=mode,seeds=[r['seed']for r in vals],transfer=H,
            local=X.tolist(),total_means=a.tolist(),last_increment=(a[-1]-a[-2]).tolist(),
            shift_scatter_over_sqrt_count=er.tolist(),peak=np.max([r['peak']for r in vals],0).tolist())
    return stage(z,f'x_{mode}_{b}_{n}_{seed}_{m}',calc)
def export():
    q={}
    for z in NINE:
        if z in ANGLES:
            files=list(DST.glob(f'v20ninepure_{z}_x_140_*.json'))
            if not files:continue
            data=sorted((get(f.name)for f in files),key=lambda a:a['settings'][:2])
            row=data[-1]
            lower=data[-2]['total_means'][-1]if len(data)>1 else None
            source=row['tag']
        else:
            source='v20ident_'+{.25:'quarter',.5:'half',.75:'threequarter'}[z]+'.json'
            row=get(source)
            lower=row['total_means'][-2]
        replicas=np.array(row['local'if z in ANGLES else'local_replicates'])[:,-1,:]
        cov=np.cov(replicas,rowvar=False,ddof=1)/len(replicas)
        assert np.allclose(np.diag(cov)**.5,row['shift_scatter_over_sqrt_count'][-1],rtol=1.e-12,atol=1.e-12)
        q[str(z)]=dict(total=row['total_means'][-1],stderr=row['shift_scatter_over_sqrt_count'][-1],
                       source=source,lower=lower,covariance=cov.tolist(),seeds=row['seeds'])
    filename='v20ninepure_exchange.json'
    if (DST/filename).exists():
        archived=get(filename)
        if all(str(z)in archived['points']and archived['points'][str(z)]['source']=='x_140_16_8_49077_24'for z in ANGLES):
            assert archived['points']==q
            return
    put(filename,dict(colors=['FFF','FFA','FAA'],points=q,
        note='Exchange only. The covariance matrix is that of the scrambled mean before fixed transfer shifts. Central lower values use a nested prefix, side lower values use independent scrambles.'))
if __name__=='__main__':
    for level in map(int,sys.argv[1].split(',')):
        for z in (list(map(float,sys.argv[2:])) or ANGLES):
            evaluate(z,LEVELS[level])
            export()
