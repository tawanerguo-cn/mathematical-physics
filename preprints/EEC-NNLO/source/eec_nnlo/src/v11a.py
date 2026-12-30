"""Check pole shift on accelerator callbacks versus independently projected weights."""
from v11a_build import WORK,ROOT,check
from v10a_repair import make,point,centre,axis,two
from math import sqrt,sin,cos
from v8b_az import DAK
from v10fix import probe,engine,np,ct,json
from v8b_group import A,W,combine,bilinear as s
import inspect
exec(inspect.getsource(make).replace('make(h','make(X,t,h').replace('t=.28;X=.56',''))
def delta(p):
    i,r,j,k,l=p
    S=sum(s(a,b) for u,a in enumerate([i,j,k,l]) for b in [i,j,k,l][:u])
    g,w,v=s(i,j),s(j,k),s(i,k)
    x=(g+w+v)/S;t=g/(g+w);X=(g+w)/(g+w+v)
    a=-x*(2-2*X+X*X*(1-2*t*(1-t)))/(X**2*t*(1-t))
    d=-(1-x)**2*(2-2*X+t*X**2)/(X**2*x*(1-t))
    I,K=combine(i,j,k);h=s(K,l);c=g*w/(g+w)
    def T(*args):
        m,n=np.array(two(*args))
        return A(m,n,r)*W([m,n,r])
    u,b,v=T(i,j,k,l),T(i,j,l,k),T(i,l,j,k)
    wt=-(a*(u-b)+d*(v-b))/(16*S)
    return wt*(1/max(h,c)-1/h),wt/max(h,c)
def total(p):
    return sum(delta(p[[i,1-i,j,3,6-j]])[0] for i in (0,1) for j in (2,4))
def run():
    new=ct.CDLL(str(WORK/'a16_0_0.so'));old=engine.lib(16,0)
    rng=np.random.default_rng(1101)
    rows=[]
    for j in range(256):
        p=make(rng.uniform(.14,.86),rng.uniform(.1,.9),10**rng.uniform(-4,-.85),rng.uniform(0,6.28))[0]
        p[1,:3]=rng.normal(size=3)
        p[1,:3]*=p[1,3]/np.linalg.norm(p[1,:3])
        q=centre(p);a,b=probe(new,q)[0],probe(old,q)[0];c=total(p)
        rows.append([c,a-b,abs(a-b-c)/(1+abs(a)+abs(b)+abs(c))])
    print('max scaled error',max(v[-1] for v in rows))
    shifts=[]
    for w in axis:
        for e in (7,9,11,13):
            h=10.**(-e)
            t=np.array([h*probe(new,centre(point(h,2*np.pi*(i+.33)/32,w)))[1] for i in range(32)])
            shifts.append([list(w),e,float(t.mean()),float(abs(t).max())])
    print(shifts[-4:])
    out=[]
    for kind in range(6):
        for j in (2,3,4,5):
            a=10.**-j
            X,t=[(a,.41),(.55,a),(.55,1-a),(a,a),(a,1-a),(1-a,a)][kind]
            ratio=.28
            h=.2704*.43*X*t*(1-t)*ratio
            p=make(X,t,h,1.12)[0]
            z=delta(p)[1]
            out.append([kind,j,h,float(abs(h*X**2*t*(1-t)*z))])
    print(out)
    return dict(check=check(),random=rows,interior=shifts,scaled=out)
if __name__=='__main__':
    res=run()
    (ROOT/'results/v11a.json').write_text(json.dumps(res,indent=1)+'\n')
