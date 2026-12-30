"""Two independent Laurent circles for the 144 rows and 432 internal pairs."""
from v20rv import raw, C, ctx, read, root
from multiprocessing import Pool
from flint import arb
from functools import lru_cache
import json, time, sys
folder=root/'results/v20rv_points'
angles=['0.5','C_parameter']
configs=[(18,'0.024',86),(24,'0.014',111)]
@lru_cache(None)
def table():
    return read()

def calc(job):
    n,r,N,j=job
    target=folder/f'n{n}_r{r}_N{N}_j{j}.json'
    if target.exists():
        old=json.loads(target.read_text(encoding='utf-8'))
        if set(angles)==set(old['values']):return
    ctx.prec=256
    b=point(n,r,j)
    X=raw(b,angles,N,table())
    data={s:{c:[v.real.mid().str(36,radius=False),v.imag.mid().str(36,radius=False)] for c,v in D.items()} for s,D in X.items()}
    assert all(v.is_finite() for D in X.values() for v in D.values())
    target.write_text(json.dumps(dict(n=n,r=r,N=N,j=j,values=data),indent=1)+'\n',encoding='utf-8')

def point(n,r,j):
    return C(r)*(C(0,2*j)*C.pi()/n).exp() if j not in (0,n//2) else C(r)*(1 if j==0 else -1)

def combine(n,r,N):
    ctx.prec=192
    data=[]
    for j in range(n//2+1):
        q=json.loads((folder/f'n{n}_r{r}_N{N}_j{j}.json').read_text(encoding='utf-8'))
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
    print(errs,values,flush=True)
    out=dict(scope='Bare 1+3 RV, single-scale loops, measured pair entirely within three-body component. 144 rows, 432 pairs. Born, b=-epsilon.',configs=configs,powers=list(range(-6,1)),values=values,scaled=errs)
    (root/'results/v20rv_answer.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 1)

