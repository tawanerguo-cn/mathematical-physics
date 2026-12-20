"""Independent all-orders comparison of direct six-axis and reduced paths in seven physical cases."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfpent65 import *
import v20rfpent65_ratio as ratio
import v20rfpent65_beta as beta
import v20rfpent65_cut as cut
from hashlib import sha256
result=results/'v20rfpent65_paths.json'
def equal(a,b):
    for j in set(a)|set(b):
        assert not s.expand(s.sympify(a.get(j,'0'))-s.sympify(b.get(j,'0'))),(j,a,b)
def direct(c,n,j,a,info,fresh=False):
    y,p=read(checkpt(c,n,j))
    if not fresh and isinstance(p,list):
        assert len(p)==5
        return y,p
    if info and not fresh:return info['direct'],info['six_axis_profile']
    _,_,v,o=plans()[j]
    D=pin.Pack(pin.mask(NN,j),EE,v,7).D
    V,P=hard.push(D,a,o)
    return {str(h):t for h,t in V.items()},P
def run(fresh=False):
    os.environ.update(RMV_PROJECT='1',RMV_HORNER='1',RMV_FOLD='0')
    obj=read(result)if result.exists()else {}
    for c,n,batch in ((6,0,range(4)),(0,-1,(0,1,2))):
        for j in batch:
            u=f'{c}_{n}_{j}'
            a=restore(tile(c,n,j))
            V,P=direct(c,n,j,a,obj.get(u),fresh)
            report={}
            if j in (0,2):Y=beta.evaluate(c,n,j)
            elif j==3:Y=ratio.main(c,n)
            else:
                Y,R=cut.evaluate(a,f'{c}_{n}')
                report=R['report']
            equal(V,Y)
            assert all(v[0]==w for v,w in zip(P,plans()[j][3]))
            obj[u]=dict(direct=V,six_axis_profile=P,equal_through_b0=True,packed=len(a),
                        input_sha256=sha256(tile(c,n,j).read_bytes()).hexdigest(),joined=report)
            save(result,obj)
            status('six-axis match',u)
            cacheclear();gc.collect()
if __name__=='__main__':run('fresh'in sys.argv)

