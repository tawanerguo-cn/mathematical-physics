"""Asymmetric Abelian four-body matrix for ordered gluon-pair residues."""
from v20mixinsert import *
@lru_cache(None)
def exe():
    BUILD.mkdir(parents=True,exist_ok=True)
    fp=BUILD/'asym.cpp';target=fp.with_suffix('.exe')
    text='#define V20MIX_ASYM\n'+source()
    if not target.exists() or not fp.exists() or fp.read_text(encoding='utf8')!=text:
        fp.write_text(text,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Isrc',str(fp),'-o',str(target)],cwd=ROOT,check=True)
    return target
def parts(z,n=18,mapping=3,az=1,tiny=1e-15):
    txt=subprocess.check_output([str(exe()),*map(str,(z,n,mapping,az,tiny,0))],cwd=ROOT)
    v=np.fromstring(txt.decode(),sep=' ').reshape(2,3,5)
    assert np.isfinite(v).all()
    return v
def evaluate(z,n=18,mapping=3,az=1,tiny=1e-15):
    return parts(z,n,mapping,az,tiny).mean(0)
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        z,n=arg.split(',');z=float(z);n=int(n)
        start=time.perf_counter();P=evaluate(z,n)
        print(z,n,P[2],round(time.perf_counter()-start,2),flush=True)
        a=dict(z=z,n=n,parts=P.tolist(),GG=P[2].tolist())
        (ROOT/f'results/v20mixasym_{z}_{n}.json').write_text(json.dumps(a,allow_nan=False,indent=1)+'\n',encoding='utf8')
