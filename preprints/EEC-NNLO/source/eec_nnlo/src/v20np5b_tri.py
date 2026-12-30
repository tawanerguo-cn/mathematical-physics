"""Independent universal correction for the B,C triple axes."""
from v20np5b import kernel,root,np,ct
from v20angtri import energies,vrule,rule
from v20np5 import read
import json
def hard(z=.5,n=64):
    # 3 unordered detector pairs = 3 possible gluon labels at fixed pair.
    a,w=rule(n);d=1-z
    f=a*z/d;g=(1-a)*z/(d+a*z);H=z/d
    m=1/(2*d*z*(d+a*z))
    v=f*g
    s=sum((2*x*H+y*y+t*t)/(y*t) for x,y,t in ((f,g,v),(g,f,v),(v,f,g)))
    return np.dot(w,s*m*(v*v/H**3))
def quad(n,m,k,color=2):
    e=np.array(list(energies(n)));kernel(color).np5b_tri.restype=None
    ans=[]
    for j in (0,1):
        angular=np.vstack([np.c_[np.full(len(c),v*v),c,w*g] for v,g,c,w,l in vrule(j,m,k)])
        row=np.zeros(2)
        for start in range(0,len(e),12):
            r=e[start:start+12];a=np.repeat(r,len(angular),axis=0);b=np.tile(angular,(len(r),1))
            x=np.ascontiguousarray(np.c_[a[:,:2],b[:,:2]],float)
            out=np.empty((len(x),2))
            kernel(color).np5b_tri(len(x),j+1,ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data))
            row+=(a[:,2]*b[:,2])@out
        ans.append(row)
    return np.array(ans)
def run(color=2):
    h=hard()
    assert abs(h-3.6385804441635003)<1.e-11,h
    if color not in (1,2):raise ValueError('colour')
    g=2 if color==1 else 1
    name='v20np5b_tri' if color==2 else 'v20np5b_tri_ffa'
    d=dict(scope='Independent zero-order B,C reference transport. Columns are old-to-old zero, then old-minus-new cutoff change.',hard_half=h*g,rows=[])
    for p in ([(4,4,7),(6,6,10),(8,8,14)] if color==2 else [(4,4,7),(6,6,10)]):
        a=quad(*p,color=color)
        d['rows'].append(dict(order=p,B_C=a.tolist(),constant=a.sum(0).tolist(),half=(g*h*a.sum(0)).tolist()))
        print(p,g*h*a.sum(0),flush=True)
        (root/f'results/{name}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
