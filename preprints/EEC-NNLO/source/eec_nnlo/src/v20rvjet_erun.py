"""Project N=(0,3,7,15) and aggregate the complete FFf channel."""
from v20rvjet_ecalc import *
from v20rvjet_lrun import Pool,sys
configs=[(12,'0.024',114),(16,'0.016',150)]
folder=results/'v20rvjet_eikpts'
def name(n,r,N,j):return folder/f'v20rvjet_eik_n{n}_r{r}_N{N}_j{j}.json'
def calc(job):
    target=name(*job)
    if target.exists():return
    n,r,N,j=job
    ctx.prec=232 if N<=120 else 292
    b=point(n,r,j)
    values=calc03715(b,N)
    out={'i'+'_'.join(map(str,k)):v for k,v in values.items()}
    out['total']=sum(values.values())
    assert all(v.is_finite() for v in out.values())
    data={k:[v.real.mid().str(32,radius=False),v.imag.mid().str(32,radius=False)] for k,v in out.items()}
    target.write_text(json.dumps(dict(job=job,values=data),indent=1)+'\n',encoding='utf-8')
def combine(n,r,N):
    ctx.prec=200
    data=[]
    for j in range(n//2+1):
        q=json.loads(name(n,r,N,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    return {k:[sum(m*(b**p*C(*v[k])).real for b,m,v in data)/n for p in range(6,-2,-1)]for k in data[0][2]}
def run(threads):
    folder.mkdir(exist_ok=True)
    jobs=[(*cfg,j) for cfg in reversed(configs) for j in range(cfg[0]//2+1)]
    start=time.time()
    with Pool(threads)as pool:
        for i,_ in enumerate(pool.imap_unordered(calc,jobs)):
            print(i+1,len(jobs),round(time.time()-start,2),flush=True)
    low,high=[combine(*cfg)for cfg in configs]
    errs={k:float(max(abs(a-b)/(1+abs(b)) for a,b in zip(low[k],row)))for k,row in high.items()}
    values={k:[u.mid().str(22,radius=False)for u in vals]for k,vals in high.items()}
    prev=json.loads((results/'v20rvjet_mixed.json').read_text(encoding='utf-8'))['partial_total']
    combined={c:[(C(u)+C(v)).real.mid().str(20,radius=False)for u,v in zip(vals,values['total']if c=='FFf'else [0]*8)]for c,vals in prev.items()}
    K={c:[(16*(-1)**j*C(v)).real.mid().str(19,radius=False) for j,v in enumerate(combined[c])]for c in ('FFf','Fff')}
    out=dict(scope='z^(-1+3b), Born bare RV, b=-epsilon. partial_total = v20rvjet_mixed.partial_total + FFf N=03715. K3q3_epsilon is in epsilon, includes all FFf and Fff.',powers=list(range(-6,2)),configs=configs,scaled=errs,values=values,partial_total=combined,K3q3_epsilon=K)
    line=json.loads((results/'v20rvjet_line.json').read_text(encoding='utf-8'))['values']
    out['FFf_K_epsilon_excluding_PS_SS_virtual']=[
        (16*(-1)**j*(C(v)-C(line['I_0_1_3']['FFf'][j])-C(line['X_0_1_3']['FFf'][j]))).real.mid().str(19,radius=False)
        for j,v in enumerate(combined['FFf'])]
    out['eik_abs_difference_K_by_power']=[float(16*abs(q-v))for q,v in zip(low['total'],high['total'])]
    print('errors',errs,'K',K,flush=True)
    (results/'v20rvjet_eik.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 1)
