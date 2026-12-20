"""Laurent coefficients of the remaining 1+3 internal box rows at z=1/2."""
from v20rv_bquad import contour,root,C,ctx,colors
from v20rv_run import point
from multiprocessing import Pool
import json,time,sys
configs=[(16,'0.024',108,15,10),(22,'0.016',148,21,14)]
folder=root/'results/v20rv_bpoints'
def path(n,r,N,M,t,j):
    return folder/f'n{n}_r{r}_N{N}_M{M}_t{t}_j{j}.json'
def calc(job):
    n,r,N,M,t,j=job
    target=path(*job)
    if target.exists():return
    ctx.prec=300
    b=point(n,r,j)
    y=contour(b,N,M,t)
    assert all(v.is_finite() for v in y.values())
    values={c:[u.real.mid().str(36,radius=False),u.imag.mid().str(36,radius=False)]for c,u in y.items()}
    target.write_text(json.dumps(dict(config=job,values=values),indent=1)+'\n',encoding='utf-8')
def load(name):
    return json.loads((root/'results'/name).read_text(encoding='utf-8'))['values']['0.5']
def combine(n,r,N,M,t):
    ctx.prec=200
    data=[]
    for j in range(n//2+1):
        q=json.loads(path(n,r,N,M,t,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {c:[sum(m*(b**k*C(*v[c])).real for b,m,v in data)/n for k in range(6,-1,-1)]for c in colors}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(*cfg,j)for cfg in configs for j in range(cfg[0]//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    l,h=[combine(*cfg)for cfg in configs]
    errs={c:float(max(abs(a-b)/(1+abs(b)) for a,b in zip(l[c],h[c])))for c in colors}
    val={c:[u.mid().str(24,radius=False)for u in vs]for c,vs in h.items()}
    m=load('v20rv_manswer.json');x=load('v19rv_answer.json')
    tot={c:[(C(m[c][j])+C(x[c][j])+C(val[c][j] if c in val else 0)).real.mid().str(22,radius=False)
            for j in range(7)]for c in m}
    print('scaled',errs,val,tot,flush=True)
    out=dict(scope='Bare 1+3 RV, remaining 72 box rows, both measured legs in the three-body component. 216 pairs. Born, b=-epsilon. all_1plus3 adds v19rv_answer and v20rv_manswer once.',configs=configs,powers=list(range(-6,1)),values={'0.5':val},all_1plus3={'0.5':tot},scaled=errs)
    (root/'results/v20rv_banswer.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 1)

