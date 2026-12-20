"""Joint box evaluation at nine angles, C parameter, and two endpoint finite parts."""
from v20rv_wide import *
from multiprocessing import Pool
import sys
configs=[(16,'0.024',86,14,8),(22,'0.016',119,19,10)]
folder=root/'results/v20rv_wpoints'
def path(n,r,N,M,t,j):
    return folder/f'n{n}_r{r}_N{N}_M{M}_t{t}_j{j}.json'
def calc(job):
    n,r,N,M,t,j=job
    target=path(*job)
    if target.exists():return
    ctx.prec=265
    b=point(n,r,j)
    x=wide(b,N,M,t)
    assert all(u.is_finite()for y in x.values()for u in y.values())
    values={s:{c:[u.real.mid().str(36,radius=False),u.imag.mid().str(36,radius=False)]for c,u in y.items()}for s,y in x.items()}
    target.write_text(json.dumps(dict(config=job,values=values),indent=1)+'\n',encoding='utf-8')
def load(name):
    return json.loads((root/'results'/name).read_text(encoding='utf-8'))['values']
def combine(n,r,N,M,t):
    ctx.prec=200
    data=[]
    for j in range(n//2+1):
        q=json.loads(path(n,r,N,M,t,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {s:{c:[sum(m*(b**k*C(*v[s][c])).real for b,m,v in data)/n for k in range(6,-1,-1)]for c in colors}for s in observables}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(*cfg,j)for cfg in configs for j in range(cfg[0]//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    low,high=[combine(*cfg)for cfg in configs]
    errs={s:{c:float(max(abs(a-b)/(1+abs(b))for a,b in zip(low[s][c],q)))for c,q in D.items()}for s,D in high.items()}
    val={s:{c:[u.mid().str(24,radius=False)for u in vs]for c,vs in D.items()}for s,D in high.items()}
    m=load('v20rv_manswer.json');x=load('v19rv_answer.json')
    tot={s:{c:[(C(m[s][c][j])+C(x[s][c][j])+C(val[s][c][j] if c in val[s] else 0)).real.mid().str(22,radius=False)
            for j in range(7)]for c in m[s]}for s in inputs}
    old=load('v20rv_banswer.json')['0.5']
    check={c:max(float(abs(C(v)-C(w))/(1+abs(C(w)))) for v,w in zip(old[c],val['0.5'][c]))for c in colors}
    print('scaled',errs,'midpoint check',check,flush=True)
    print('C parameter all 1+3 finite',{c:v[-1] for c,v in tot['C_parameter'].items()},flush=True)
    out=dict(scope='Bare 1+3 RV, last 72 box rows and both measured legs in triplet, 216 row-pairs. Born, b=-epsilon. C_parameter is the original dimensional order. M0, M1, C_openFP are endpoint-subtracted in z before b extraction, equivalent to FP after b. all_1plus3 adds v19rv_answer and v20rv_manswer exactly once. Supersedes v20rv_banswer (same boxes).',configs=configs,powers=list(range(-6,1)),values=val,all_1plus3=tot,scaled=errs,midpoint_scaled=check)
    (root/'results/v20rv_wanswer.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 1)

