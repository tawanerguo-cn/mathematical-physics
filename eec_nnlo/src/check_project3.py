"""Direct phase-space tests of regulated detector coefficients. No analytic projection used on MC side."""
from verify_poly3 import *
from multiprocessing import Pool

def sample(job):
    n,z,N,L,K,m,seed=job
    v=qmc.Sobol(5 if n==4 else 8,seed=seed).random_base2(m)
    p,j=events(v,n)
    d={}
    for pair,(a,b,mult) in sectors(n).items():
        t,w=af.push(p[:,:,1:],a,b,z,2)
        q=np.concatenate([af.norm(t)[:,:,None],t],axis=2)
        F=tree(q,N,L,K)
        e=invariants(q)
        if n==4:
            d['sub:'+pair]=float(np.mean(j*w*mult*F*sum(e[0]**i*float(rat(x)) for i,x in enumerate(antcoef(L)))))
            # Direct four-body truncated loop kernel. Chunk the auxiliary simplex grids.
            H=np.concatenate([direct(r,trunc=(N,K,2)) for r in np.array_split(q,max(1,len(q)//512))])
            d['H:'+pair]=float(np.mean(j*w*mult*H))
        else:d['real:'+pair]=float(np.mean(j*w*mult*F))
    return d

def run(N=1,L=1,K=2,m=14,seeds=12):
    mp.dps=45
    out=[]
    d=json.loads((ROOT/('results/rr3_%d_%d_%d_6.json'%(N,L,K))).read_text())
    d.update(H=json.loads((ROOT/('results/v3_%d_%d_2.json'%(N,K))).read_text())['H'])
    with Pool(3) as pool:
        for v in ('.25','.5','.75'):
            for n in (5,4):
                jobs=[(n,float(v),N,L,K,m,52833+n*19361+k) for k in range(seeds)]
                res=pool.map(sample,jobs)
                for name in res[0]:
                    x=np.array([r[name] for r in res])
                    key,pair=name.split(':')
                    ref=evaluate(read(d[key][pair]),v)
                    err=float(x.std(ddof=1)/np.sqrt(len(x)))
                    diff=float(x.mean())-float(ref)
                    row=dict(z=v,pair=name,analytic=mp.nstr(ref,30),direct=float(x.mean()),SE=err,diff=diff,pull=diff/err)
                    out.append(row)
                    print(v,name,row['direct'],str(row['analytic'])[:14],row['pull'],flush=True)
    dest=ROOT/('results/check_project3_%d%d%d.json'%(N,L,K))
    dest.write_text(json.dumps(dict(N=N,L=L,K=K,R=2,power=m,seeds=seeds,rows=out),indent=2)+'\n')
    assert max(abs(x['pull']) for x in out)<6
if __name__=='__main__':run(*map(int,sys.argv[1:]))
