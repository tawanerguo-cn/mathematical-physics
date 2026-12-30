"""Reuse the sorted C4 projective charts with 4D Mellin weights."""
from v20cmmix import *
import subprocess
def source():
    def f(n):return (ROOT/'src'/n).read_text(encoding='utf8')
    base=f('v20four.cpp').split('struct Image')[0]
    base=base.replace('#include "kernels.hpp"','').replace('mxrate=12','mxrate=32')
    c=f('v20four_moment.cpp').split('#include "v20four.cpp"')[1].split('void moment4')[0]
    c=c.replace('M4 mat;', 'M4 mat;int edge[6][4];')
    c=c.replace('if(!e[j])','R.edge[j][k]=e[j];if(!e[j])')
    return base+c+f('v20cmmix_four.hpp')
@lru_cache(None)
def build():
    s=source()
    BUILD.mkdir(parents=True,exist_ok=True)
    path=BUILD/'four.cpp';exe=BUILD/'four.exe'
    if not path.exists() or not exe.exists()or path.read_text(encoding='utf8')!=s:
        path.write_text(s,encoding='utf8')
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno',
                        '-Isrc',str(path),'-o',str(exe)],cwd=ROOT,check=True)
    return exe
def run(n,charts=32,tiny=1e-15,p=1):
    t=time.perf_counter()
    s=subprocess.check_output([str(build()),*map(str,(n,p,tiny,charts))],cwd=ROOT)
    x=np.fromstring(s.decode('ascii'),sep=' ').reshape(5,5)
    assert np.isfinite(x).all()
    obj=dict(GF=x[:2].tolist(),GA=x[2:4].tolist(),asym=x[4].tolist(),n=n,charts=charts,p=p,tiny=tiny,seconds=time.perf_counter()-t)
    print(n,charts,round(obj['seconds'],2),x,flush=True)
    save(f'v20cmmix_four_{n}_{charts}',obj)
    if n>=14:save('v20cmmix',dict(**three(),**obj))
    return obj
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):run(n)
