from v11weight import ROOT,subprocess,np,delta,code
from concurrent.futures import ThreadPoolExecutor
import json
path=ROOT/'build/v16joint'
def generate():
    path.mkdir(exist_ok=True,parents=True)
    (path/'w.hpp').write_text(code(3)+code(4)+delta())
    s=(ROOT/'src/v11weight.cpp').read_text().replace('1-log(arg*edge[i]', '1-2*log(*std::min_element(edge,edge+6)/(X*X*Y*Y))-log(arg*edge[i]').replace('int s=4+(i&2),t=2+2*(i&1);','int s=8+(i&2),t=6+2*(i&1);')
    (path/'main.cpp').write_text('#include <algorithm>\n'+s)
    subprocess.run(['g++','-I'+str(ROOT/'src'),'-I'+str(path),'-O3','-std=c++17',str(path/'main.cpp'),'-o',str(path/'w')],check=True)
def point(z,n):
    r=np.array(list(map(float,subprocess.check_output([str(path/'w'),str(z),str(n)]).split()))).reshape(5,5)
    return (r[:,:3]*np.array([1,-1,1])).tolist()
if __name__=='__main__':
    generate()
    out={}
    with ThreadPoolExecutor(2) as pool:
        for n in [12,20]:
            zs=[.50,.25,.75,.90,.10,.95,.05,.01,.99]
            for z,v in zip(zs,pool.map(lambda z:point(z,n),zs)):
                out.setdefault(z,{})[n]=v
                print(z,n,v[0],flush=True)
    (ROOT/'results/v16joint_sector.json').write_text(json.dumps(out,indent=1)+'\n')
