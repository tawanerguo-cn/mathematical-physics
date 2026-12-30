"""Audit projected three-body weights and repeat the joint rays in all windows."""
from v7a_windows import WORK,ROOT,ct,np
from v5ad_limits import mp,make,rotate
import json
def run():
    mp.dps=50
    lib=ct.CDLL(str(WORK/'w16_soft.so'))
    lat=np.asarray((.01,.05,.1,.25,.5,.75,.9,.95,.99))
    def probe(q):
        p=np.asarray([[str(x) for x in (*z,e)] for z,e in q],np.longdouble)
        y=np.zeros((4,10),np.longdouble)
        lib.winprobe(ct.c_void_p(p.ctypes.data),ct.c_void_p(y.ctypes.data))
        return y
    rays={}
    for soft,legs in [([3],[4,5]),([5],[3,4]),([5],[4,3]),([3],[5,4])]:
        name='S'+str(soft[0])+'C'+''.join(map(str,legs))
        rows=[]
        for j in [3,4,5,6]:
            p=make(5,[legs],soft,mp.mpf(10)**-j)
            old,comp,real,wt=np.mean([probe(p),probe(rotate(p,legs))],axis=0)
            den=abs(real)+abs(real[0])
            rows.append([j,*[float(np.max(abs(a[1:])/den[1:])) for a in [old,comp]]])
        assert rows[-1][2]<5e-6 and rows[-1][1]>1e-4
        rays[name]=rows
    # Compare the invariant ratio used in the compensator to the
    # three-body measurement made on physical vectors, without A30.
    dif=[]
    for k in (0,1,2,3,4):
        p=make(3,[],[3],mp.mpf(10)**-k)
        inp=np.array([[str(t) for t in (*z,e)] for z,e in p],np.longdouble)
        out=np.zeros((2,9),np.longdouble)
        lib.wratio(ct.c_void_p(inp.ctypes.data),ct.c_void_p(out.ctypes.data))
        dif.append(float(np.max(abs(out[0]-out[1])/(1+abs(out[0])))))
    assert max(dif)<1.e-10
    obj=dict(ray_columns=['minus_log10_lambda','max_uncompensated','max_compensated'],
          denominator='abs(mean real window)+abs(mean real I0)',rays=rays,three_body_ratio_error=dif)
    (ROOT/'results/v7a_window_probe.json').write_text(json.dumps(obj,indent=1)+'\n')
    print(obj)
if __name__=='__main__':run()
