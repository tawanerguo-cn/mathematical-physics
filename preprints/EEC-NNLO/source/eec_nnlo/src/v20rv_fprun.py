"""Endpoint and C finite parts with named weight conventions for all 1824 1+3 RV pairs."""
from v20rv_fp import *
from v20rv_widerun import path as shape_path,configs,load
from multiprocessing import Pool
import sys
folder=root/'results/v20rv_fppoints'
names=['M0','M1','C_openFP','ratio0','ratio1','cross_C','nonbox_C_shift']
def path(n,r,N,M,t,j):
    return folder/f'n{n}_r{r}_N{N}_M{M}_t{t}_j{j}.json'
def calc(job):
    target=path(*job)
    n,r,N,M,t,j=job
    ctx.prec=270
    b=point(n,r,j)
    if target.exists():
        q=json.loads(target.read_text(encoding='utf-8'))
        if q.get('ratio_version')==2:return
        # First run added an extra coefficient to the n=1, slope=6 log-ratio conversion.
        patch=extra_box(b,N+50,t,old_offset=True)
        q['ratio_version']=2
        q['ratio_adjustment_max']=max(float(abs(v[0]))for v in patch.values())
        for c in colors:
            x=C(*q['values']['ratio0'][c])-patch[c][0]
            q['values']['ratio0'][c]=[u.mid().str(36,radius=False)for u in (x.real,x.imag)]
        target.write_text(json.dumps(q,indent=1)+'\n',encoding='utf-8')
        return
    T=table()
    c0=cross(b,N+6)
    c1=nonbox(b,T)
    c2=corr_nonbox(b,T,M+4,t)
    c3=extra_box(b,N+50,t)
    bx=json.loads(shape_path(*job).read_text(encoding='utf-8'))['values']
    def boxes(c,k):return C(*bx[k][c])if c in bx[k]else C(0)
    out=defaultdict(dict)
    for c in allcols:
        for i in [0,1]:
            x=c0[c][i+1]+c1[c][i]+c2[c][i]+boxes(c,'M'+str(i))
            out['M'+str(i)][c]=x
            out['ratio'+str(i)][c]=x+c3[c][i]+(c2[c][3] if not i else 0)
        out['C_openFP'][c]=c0[c][3]+c2[c][2]+boxes(c,'C_openFP')
        out['cross_C'][c]=c0[c][0]
        out['nonbox_C_shift'][c]=c2[c][2]
    assert all(v.is_finite()for row in out.values()for v in row.values())
    values={s:{c:[v.real.mid().str(36,radius=False),v.imag.mid().str(36,radius=False)]for c,v in row.items()}for s,row in out.items()}
    target.write_text(json.dumps(dict(job=job,ratio_version=2,values=values),indent=1)+'\n',encoding='utf-8')
def combine(n,r,N,M,t):
    ctx.prec=200
    ref=load('v20rv_manswer.json')['C_parameter']
    data=[]
    for j in range(n//2+1):
        q=json.loads(path(n,r,N,M,t,j).read_text(encoding='utf-8'))
        data.append((point(n,r,j),1 if j in (0,n//2)else 2,q['values']))
    D={s:{c:[sum(m*(b**k*C(*v[s][c])).real for b,m,v in data)/n for k in range(6,-1,-1)]for c in allcols}for s in names}
    for c,row in D['C_openFP'].items():
        for i,v in enumerate(ref[c]):row[i]+=C(v).real
    return D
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
    old=load('v19rv_answer.json')['C_parameter']
    check={c:max(float(abs(C(v)-C(w))/(1+abs(C(w))))for v,w in zip(old[c],val['cross_C'][c]))for c in allcols}
    print('scaled',errs,'cross C',check,flush=True)
    print('finite',{s:{c:v[-1]for c,v in row.items()}for s,row in val.items()},flush=True)
    out=dict(scope='Bare RV, 1824 1+3 pairs. Entries 0 through 4 are alternative open finite-part projections. M0 and M1 with pure z or 1-z regulators, ratio0/ratio1 with z^alpha (1-z)^(1-alpha), C_openFP pure endpoint FP. No contact terms. cross_C and nonbox_C_shift are diagnostic partial sums.',configs=configs,powers=list(range(-6,1)),values=val,scaled=errs,cross_C_scaled=check)
    (root/'results/v20rv_fpanswer.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 1)

