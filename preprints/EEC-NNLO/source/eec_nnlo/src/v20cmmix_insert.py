"""C moment of the single-soft branch, on the same Mellin charts as GF."""
from v20cmmix_four import *
from v20mixinsert import source as prior
from v20cmmix_four import source as initial
@lru_cache(None)
def build():
    f=initial();u=prior()
    seg=u[u.index('struct Branch {'):u.index('struct Edge {')]
    cfg=(ROOT/'src/v20cmmix_dipole.hpp').read_text(encoding='utf8')
    f=f[:f.index('struct C4 {')]+seg+cfg+f[f.index('void block('):]
    f=f[:f.index('        NodeTerm cells')]+'''        NodeTerm cells[6][6][2];
        int num=end[0]+end[1]+end[2]+end[3];
        for(int h=0;h<6;h++)for(int w=0;w<6;w++)for(int j=0;j<2;j++)cells[h][w][j].init(cfg[h].terms[w].terms[j],t,end);
'''+f[f.index('        for(int m=0;m<n;m++){'):]
    f=f[:f.index('                    const T lf=')]+'''                    for(int w0=0;w0<6;w0++)cfg[h].terms[w0].eval(logs,cells[h][w0],w*f[0],num,out[4]);
'''+f[f.index('                }\n            }\n        }\n    }\n}\nint main('):]
    BUILD.mkdir(parents=True,exist_ok=True)
    path=BUILD/'insert.cpp';exe=BUILD/'insert.exe'
    if not path.exists()or not exe.exists()or path.read_text(encoding='utf8')!=f:
        path.write_text(f,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-Isrc',str(path),'-o',str(exe)],cwd=ROOT,check=True)
    return exe
def run(n,charts=32,tiny=1e-15,p=1):
    t=time.perf_counter()
    s=subprocess.check_output([str(build()),*map(str,(n,p,tiny,charts))],cwd=ROOT)
    x=np.fromstring(s.decode('ascii'),sep=' ').reshape(5,5)[4]
    assert np.isfinite(x).all()
    obj=dict(Sg=x.tolist(),n=n,charts=charts,p=p,tiny=tiny,seconds=time.perf_counter()-t)
    print(n,charts,round(obj['seconds'],2),x,flush=True)
    save(f'v20cmmix_insert_{n}_{charts}',obj)
    return obj
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):run(n)
