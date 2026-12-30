"""1+3 RV bubbles, one- and two-mass triangles. Four FFf box rows sum to zero."""
from v20rv_run import point, table, root, C, ctx
from v20rv_tkernel import evaluated
from multiprocessing import Pool
import json, time, sys
folder=root/'results/v20rv_mpoints'
angles=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter']
configs=[(18,'0.024',100),(24,'0.014',134)]
def path(n,r,N,j):
    return folder/f'n{n}_r{r}_N{N}_j{j}.json'
def calc(job):
    n,r,N,j=job
    target=path(*job)
    if target.exists():
        old=json.loads(target.read_text(encoding='utf-8'))
        if set(angles)==set(old['values']):return
    ctx.prec=310
    b=point(n,r,j)
    X=evaluated(b,table(),N,angles,sector='all')
    data={s:{c:[v.real.mid().str(40,radius=False),v.imag.mid().str(40,radius=False)]for c,v in D.items()}for s,D in X.items()}
    assert all(v.is_finite() for D in X.values() for v in D.values())
    target.write_text(json.dumps(dict(n=n,r=r,N=N,j=j,values=data),indent=1)+'\n',encoding='utf-8')
def combine(n,r,N):
    ctx.prec=224
    data=[]
    for j in range(n//2+1):
        q=json.loads(path(n,r,N,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {s:{c:[sum(m*(b**k*C(*v[s][c])).real for b,m,v in data)/n for k in range(6,-1,-1)]for c in data[0][2][s]}for s in angles}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(n,r,N,j)for n,r,N in configs for j in range(n//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    low,high=[combine(*cfg)for cfg in configs]
    errs={s:{c:float(max(abs(a-b)/(1+abs(b)) for a,b in zip(low[s][c],q)))for c,q in D.items()}for s,D in high.items()}
    values={s:{c:[u.mid().str(24,radius=False)for u in vs]for c,vs in D.items()}for s,D in high.items()}
    print('scaled',max(max(v.values())for v in errs.values()),errs,flush=True)
    out=dict(scope='Bare 1+3 RV, all bubbles and triangles and the vanishing FFf boxes, both measured legs in the three-body component. 232 rows, 696 pairs. Born, b=-epsilon. Overlaps results/v20rv_answer.json.',configs=configs,powers=list(range(-6,1)),values=values,scaled=errs)
    (root/'results/v20rv_manswer.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 1)

