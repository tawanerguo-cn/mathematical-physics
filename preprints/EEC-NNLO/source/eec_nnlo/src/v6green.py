from v6angle import *
def compilegreen():
    if not (work/'anglebase.hpp').is_file():build()
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fPIC','-shared','-I.',str(base/'src/v6green.cpp'),str(base/'build/v5d5/kernel.o'),'-l:libgfortran.so.5','-o','green.so'],check=True,cwd=work)
def sample(args):
    p,seed,h,c=args
    fn=ct.CDLL(str(work/'green.so')).compare
    x=qmc.Sobol(9,seed=seed,bits=52).random_base2(p)
    y=np.zeros((len(x),20))
    fn(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(h),ct.c_double(c))
    assert np.isfinite(y).all()
    return dict(power=p,seed=seed,h=h,eta=c,mean=y.mean(0).tolist())
def produce():
    with Pool(2) as pool,open(base/'data/v6green.jsonl','w') as out:
        for s in pool.imap(sample,[(14,73210+i,.00015,c) for c in (0.,.003) for i in range(20)]):
            print(json.dumps(s),file=out,flush=True)
def summarize():
    rows=read('data/v6green.jsonl')
    with open(base/'results/v6green.csv','w') as out:
        w=csv.writer(out);w.writerow(['eta','obs','green','se','flow','flow_se','delta','paired_se','pull','free_exact'])
        for c in (0.,.003):
            x=np.array([t['mean'] for t in rows if t['eta']==c])
            assert len(x)==20
            for j,o in enumerate([*zs,'I0']):
                a,b=(x[:,j],x[:,j+9]) if j<9 else (x[:,19],x[:,18])
                def stat(t):return [t.mean(),t.std(ddof=1)/len(x)**.5]
                v=stat(a-b)
                w.writerow([c,o,*stat(a),*stat(b),*v,v[0]/v[1],hyp2f1(3,3,8,o)/504 if not c and j<9 else ''])
    print((base/'results/v6green.csv').read_text())
if __name__=='__main__':
    if 'run' in sys.argv:compilegreen();produce()
    summarize()
