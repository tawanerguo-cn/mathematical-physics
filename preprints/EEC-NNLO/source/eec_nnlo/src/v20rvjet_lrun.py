"""Contour extraction of the nonoverlapping single-edge class, incl. complete Fff."""
from v20rvjet_line import *
from multiprocessing import Pool
import sys
folder=results/'v20rvjet_linepts'
configs=[(16,'0.024',135),(22,'0.016',178)]
def name(n,r,N,j):return folder/f'v20rvjet_n{n}_r{r}_N{N}_j{j}.json'
def calc(job):
    target=name(*job)
    if target.exists():return
    n,r,N,j=job
    ctx.prec=275
    b=point(n,r,j)
    x=solve(b,N)
    out={'isolated':defaultdict(lambda:C(0)),'connected':defaultdict(lambda:C(0))}
    for (c,connected,masks),val in x.items():
        out['connected'if connected else 'isolated'][c]+=val
        out.setdefault(('X'if connected else 'I')+'_'+('_'.join(map(str,masks))),{})[c]=val
    out['Fff_full']={'Fff':sum(out[k]['Fff'] for k in ('isolated','connected'))}
    values={k:{c:[u.real.mid().str(36,radius=False),u.imag.mid().str(36,radius=False)]for c,u in row.items()}for k,row in out.items()}
    target.write_text(json.dumps(dict(job=job,values=values),indent=1)+'\n',encoding='utf-8')
def combine(n,r,N):
    ctx.prec=200
    data=[]
    for j in range(n//2+1):
        q=json.loads(name(n,r,N,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {k:{c:[sum(m*(b**p*C(*v[k][c])).real for b,m,v in data)/n for p in range(6,-2,-1)]for c in row}for k,row in data[0][2].items()}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(*cfg,j) for cfg in configs for j in range(cfg[0]//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    low,high=[combine(*cfg)for cfg in configs]
    errs={k:{c:float(max(abs(a-b)/(1+abs(b))for a,b in zip(low[k][c],row)))for c,row in q.items()}for k,q in high.items()}
    values={k:{c:[u.mid().str(24,radius=False)for u in vals]for c,vals in row.items()}for k,row in high.items()}
    split=json.loads((results/'v20rvjet_split.json').read_text(encoding='utf-8'))['values']['total']
    combined={c:[(C(u)+C(v)).real.mid().str(22,radius=False)for u,v in zip(vals,values['connected'].get(c,[0]*8))]for c,vals in split.items()}
    out=dict(scope='z^(-1+3b), Born bare RV, b=-epsilon. Isolated is a validation subset. partial_total = v20rvjet_split.total + connected. Fff is complete.',powers=list(range(-6,2)),configs=configs,scaled=errs,values=values,partial_total=combined)
    print('errors',errs,'combined',combined,flush=True)
    (results/'v20rvjet_line.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 1)

