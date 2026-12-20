"""Independent, importance-sampled paired response to the event-shape floor."""
from v6c import *

def build():
    import subprocess
    from v5c_build import fc,sources
    src=(ROOT/'src/v5c_moment.cpp').read_text()
    src=src[:src.index('// Generate the reduced')]
    src=src.replace('constexpr int W=10;','const Real D6=1e-6L,W6=log1pl(1/D6),PI6=acosl(-1);')
    src=src.replace('return (a==2?.25/sqrt(yz):cbrt(yz)/(9*yz))/U;', 'return 1/(W6*W6*(A/S+D6)*(B/U+D6)*U);')
    WORK.mkdir(exist_ok=True,parents=True)
    (WORK/'log.hpp').write_text(src)
    (WORK/'gap.f').write_text(sources()['sub'])
    subprocess.run(fc()+['-freal-8-real-10','-ffixed-line-length-72','-O1','-fPIC','-c','gap.f'],cwd=WORK,check=True)
    subprocess.run(['g++','-DEXTENDED=1','-fPIC','-I.','-shared','-Wl,-Bsymbolic','-O3','-std=c++17','-march=native',ROOT/'src/v6c_gap.cpp','gap.o','-o','gap.so','-lm'],cwd=WORK,check=True)
def main(n,power,count,start):
    fn=ct.CDLL(str(WORK/'gap.so')).gap
    fn.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_void_p]
    fn.restype=None
    avg=[]
    with (WORK/f'gap{n}.jsonl').open('w') as out:
        for seed in range(start,start+count):
            t=time.time()
            x=block(n,seed,power)
            y=np.zeros((len(x),6))
            fn(n,len(x),x.ctypes.data,y.ctypes.data)
            assert np.isfinite(y).all() and y[:,5].sum()==0
            avg.append(y[:,:4].mean(0))
            item=dict(n=n,seed=seed,power=power,mean=avg[-1].tolist(),accepted=int((y[:,4]>0).sum()),hard_below_floor=int(y[:,5].sum()),peak=float(abs(y[:,:4].sum(1)).max()/len(x)))
            print(json.dumps(item),file=out,flush=True)
            print(n,seed,'%.2fs'%(time.time()-t),item['accepted'],round(item['peak'],5),np.mean(avg,0).round(5),np.sum(avg)/len(avg),np.std(np.sum(avg,1))/max(1,len(avg)-1)**.5,flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:build()
    else:main(*map(int,sys.argv[1:]))
