"""Change dipole exponent to -2 epsilon. The subtracted W remainder must
be affine in the power through first order, unlike the bare integral."""
from v11residual import *
from v11weight import path,subprocess,ROOT
from concurrent.futures import ThreadPoolExecutor
def build():
    code=(root/'src/v11weight.cpp').read_text()
    code=code.replace('delta(t[0]','if(false)delta(t[0]').replace('tree3(t[0]','if(false)tree3(t[0]')
    code=code.replace('T l=1-log(arg*edge[i]/','T l=1-log(arg)-2*log(edge[i]/').replace('int s=4+(i&2),t=2+2*(i&1)','int s=4+2*(i&2),t=2+4*(i&1)')
    code=code.replace('j<5;j++)for','j<1;j++)for').replace('for(auto &p:res)for(T x:p)','for(T x:res[0])')
    (path/'check.cpp').write_text(code)
    subprocess.run(['g++','-I'+str(ROOT/'src'),'-I'+str(path),'-march=native','-O3','-std=c++17',str(path/'check.cpp'),'-o',str(path/'check')],check=True)
def run():
    build()
    mp.dps=34
    k,q,g,p=series(constants)
    grid=pts('v9cone_grid');ref=pts('v11weight')
    a0,a1=aux()
    h=pol(2*ratio((),1)**2*tree(2))
    a2=np.array([float(h.coeff(b,j).subs({Z:s.zeta(2),V:s.zeta(3),T:s.zeta(4)}))*(-1)**j for j in range(5)])
    out={}
    def get(z):
        return np.array(list(map(float,subprocess.check_output([str(path/'check'),str(z),'21']).split())))
    with ThreadPoolExecutor(4) as pool:
        for z,w in zip(ref,pool.map(get,ref)):
            l=series(lambda e:[projection(mp.mpf(str(z)),e)((j,0,0))for j in (1,2,3)])
            G,A,D,E=np.array(grid[z]['22'],float)
            zero=mul(k,2*G+4*E-mul(2*a0,l[0]))
            one=mul(k,np.array(ref[z]['21'][0]))-mul(a1,l[1])
            two=mul(k,w)-mul(a2,l[2])
            diff=two-2*one+zero
            print(z,zero,one,two,diff,flush=True)
            out[z]=dict(zero=zero.tolist(),one=one.tolist(),two=two.tolist(),curvature=diff.tolist(),scale=float(abs(diff[3])/(1+abs(one[3]))))
    (root/'results/v11power.json').write_text(json.dumps(dict(points=out),indent=1)+'\n')
if __name__=='__main__':run()
