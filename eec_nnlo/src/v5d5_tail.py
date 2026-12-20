"""Replay the two narrow-gate shells and check the 42 paired Sobol replicas."""
import argparse,ctypes as ct,json,subprocess,tempfile
from multiprocessing import Pool
from v5d5_summary import root,read,se,np

DEST=root/'data/v5d5_tail.jsonl'
SEEDS=range(824601,824643)
GROUPS=('other','m34','ratio10_1000','both_soft_g','soft34')
# Columns are M0 and h=1 projections at .01, .5 and .99.
BINS=[27,9,13,17]
HOOK=r"""
   Inv r;r.fill(p);
   int off=(m<=1e-7?0:20);
   auto record=[&](int group){
     int j=off+4*group;
     for(int k:{27,9,13,17})res[j++]+=acc.d[k]*wt;
   };
   if(r.s[2][3]!=m){record(0);return;}
   record(1);
   double R=(r.s[2][4]+r.s[3][4])/m,E=p[2].e+p[3].e;
   if(R>=10&&R<1000)record(2);
   if(pair&&triple&&p[4].e/E<0.1)record(3);
   if(m>=.03*E*E)record(4);
"""
def compile_probe(directory):
    src=(root/'src/v5d5.cpp').read_text()
    for old,new in [
        ('res+=D*nc+1','res+=40'),('res[D*nc]=isfinite(b)?b:0;',''),
        ('if(!(m>cuts[0])||(mode==6&&m>1e-7))return;','if(!(m>1e-8)||m>1e-6)return;'),
        ('for(int c=0;c<nc&&m>cuts[c];c++)for(int k=0;k<D;++k)res[c*D+k]+=acc.d[k]*wt;',HOOK)]:
        assert src.count(old)==1,old
        src=src.replace(old,new)
    name=directory+'/tail.so'
    subprocess.run(['g++','-std=c++17','-O3','-fno-math-errno','-march=native','-fPIC','-shared',
                    '-x','c++','-','-x','none',root/'build/v5d5/kernel.o','-l:libgfortran.so.5','-o',name],
                   input=src,text=True,check=True)
    return name
def run(arg):
    from scipy.stats import qmc
    seed,name=arg
    scan=ct.CDLL(name).scan
    engine=qmc.Sobol(9,seed=seed)
    cuts=np.array([1e-8]);v=np.zeros(40)
    for _ in range(32):
        x=np.ascontiguousarray(engine.random(2**14));r=np.zeros((len(x),40))
        ptr=lambda a:ct.c_void_p(a.ctypes.data)
        bad=scan(len(x),ptr(x),ptr(r),5,1,ptr(cuts))
        assert bad==0 and np.isfinite(r).all()
        v+=r.sum(0)
    return (v/2**19).reshape(2,5,4)
def load(path):
    rows=[json.loads(x) for x in path.read_text().splitlines()]
    assert [x['seed'] for x in rows]==list(SEEDS)
    return np.array([[r[k] for k in GROUPS] for r in rows]).transpose(0,2,1,3)
def summarize(A):
    data=[]
    for name in ['gate','delta','shell']:
        rows,c,V,_=read(root/('data/v5d5_'+name+'.jsonl'))
        assert [x['seed'] for x in rows]==list(SEEDS) and all(x['power']==19 for x in rows)
        data.append(V)
    v=data[0]+data[1]
    ref=np.stack([data[2][:,0,:],v[:,0,:]-v[:,1,:]],axis=1)[:,:,BINS]
    err=np.max(abs(A[:,:,:2,:].sum(2)-ref))
    print('max shell closure',err)
    assert err<1.e-8
    for i in [1,0]:
        total=ref[:,i]
        print('shell',10.**(-8+i),10.**(-7+i),' M0, .01, .5, .99')
        for g,X in [('total',total)]+[(name,A[:,i,j]) for j,name in enumerate(GROUPS)]:
            share=((X-X.mean(0))*(total-total.mean(0))).mean(0)/total.var(0)
            print(g,'mean',X.mean(0).round(6),'SE',se(X).round(6),'cov/var',share.round(4))
        j=np.argmax(abs(total),0)
        peak=total[j,np.arange(4)]
        print('negative counts',(total<0).sum(0),'extreme seed',SEEDS.start+j,'peak',peak,
              'leave out',(total.sum(0)-peak)/41,
              'share',(peak-total.mean(0))**2/((total-total.mean(0))**2).sum(0))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--replay',type=int,metavar='WORKERS')
    p.add_argument('--write',action='store_true',help='save the replay as the new checkpoint')
    args=p.parse_args()
    if args.replay:
        with tempfile.TemporaryDirectory() as tmp:
            name=compile_probe(tmp)
            with Pool(args.replay) as pool:A=np.array(pool.map(run,[(s,name) for s in SEEDS],chunksize=1))
        if DEST.exists():
            old=load(DEST)
            print('max replay difference',np.max(abs(A-old)))
            np.testing.assert_allclose(A,old,atol=1e-8,rtol=1e-8)
        summarize(A)
        if args.write:
            with DEST.open('w') as f:
                for s,v in zip(SEEDS,A):
                    print(json.dumps({'seed':s,**{k:v[:,j].tolist() for j,k in enumerate(GROUPS)}},
                                     separators=(',',':')),file=f)
    else:summarize(load(DEST))
