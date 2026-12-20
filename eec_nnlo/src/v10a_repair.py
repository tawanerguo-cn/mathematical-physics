"""Check the raw 90 callbacks and the unsplit D40 replacement in a fixed-cut interior."""
from v10a_shift import *
from v9a_cert import double
from v9a_poles import A,W
import inspect as inspect_code
from v10a_split import add,mul
from v9a_cert import s as ss
env=dict(s=ss,add=add,mul=mul,sqrt=sqrt)
exec(inspect_code.getsource(double).replace('h.sqrt()','sqrt(h)'),env)
two=env['double']
axis=[(3,4,0),(-4,-3,0),(0,1,-2),(1,1,1),(-1,-1,-1)]
def point(h,phi,dir):
    # Exact null-rotation lift of the Arb h=0 witnesses.
    p,_=make(h,phi)
    angle=np.arctan2(.6,.8)-.63
    # rotating all four internal lines adjusts the transverse direction.
    p[:,:2]=p[:,:2]@np.array([[cos(angle),sin(angle)],[-sin(angle),cos(angle)]])
    p[1,:3]=np.array(dir)*p[1,3]/np.linalg.norm(dir)
    return p
def project(h,phi,w):
    p=point(h,phi,w);q=centre(p)
    yy=inspect(5,10,p=q)[2][0,0,:91]
    order=[11,12,13,14,63,64,65,66]
    local=yy[order].sum()
    z=ct.CDLL(str(ROOT/'build/v6ab/k5_10.so'))
    fn=z.d40i_;fn.restype=ct.c_longdouble
    D=fn(*[ct.byref(ct.c_int(i)) for i in [1,3,4,5]])
    i,r,j,k,l=p
    I,K=combine(i,j,k);S=s(I+K+l,I+K+l)/2
    m=I*S/s(I,K+l);n=i+j+k+l-m
    alt=-D*A(m,n,r)*W([m,n,r])/16
    u=np.array(q,np.longdouble)
    v=np.zeros(8,np.longdouble)
    lib(16,0).probe(ct.c_void_p(u.ctypes.data),ct.c_void_p(v.ctypes.data))
    return np.array([v[0],local,alt,v[0]-local+alt,v[0]-local+alt+harmonic(p),yy.sum()-v[0]],float)*h
def run():
    ref=json.loads((ROOT/'results/v10a_split.json').read_text())
    out=[]
    for i,w in enumerate(axis):
        r=ref['witness'][i];assert list(w)==r['axis']
        rows=[]
        for m in (5,7,9,11):
            h=10.**(-m)
            q=np.array([project(h,2*pi*(n+.33)/16,w) for n in range(16)])
            rows.append(dict(h=h,mean=q.mean(0).tolist(),peak=np.max(abs(q),0).tolist()))
        print(w,r['value'],rows[-1]['mean'],rows[-1]['peak'][4])
        out.append(dict(w=w,limit=r['value'],rows=rows))
    return out
if __name__=='__main__':
    out=run()
    (ROOT/'results/v10a_repair.json').write_text(json.dumps(out,indent=1)+'\n')
