"""Global recoil representation of H5 for C. K sphere in finite real logarithms."""
from v20cms import *
from v20singreal_gen import RAW,real,inv
import subprocess
WORK=ROOT/'build/v20cms';DLL=WORK/'sphere.dll'
def graph():
    vec={};rows=[];mon=[]
    add=lambda v:vec.setdefault(v,len(vec))
    src=list(real(tuple(range(5))))
    names=sorted({j for t,d in src for j in d if j&16})
    assert len(names)==10
    idx=[add(inv(j))for j in names]+[add(tuple(int(i==j)for i in range(16)))for j in range(10,14)]
    axes=[min(i&15,15-(i&15))for i in names]+[1,2,4,7]
    null=[int(i.bit_count()==2)for i in names]+[0]*4
    check=[]
    for t,d in src:
        a=len(mon);order=0
        def deg(v):return int(len(set(v[i]for i in (3,6,8,9)))>1)
        for terms,c in t.items():
            if c:
                assert c.denominator==1
                mon.append([int(c)]+[add(q)for q in terms])
                order=max(order,sum(map(deg,terms)))
        m=[names.index(j)for j in d if j&16]
        assert len(m)==len(set(m))
        check.append((order,len(m),len({axes[k]for k in m})))
        rows.append([a,len(mon),sum(1<<i for i in m)]+[add(inv(j))for j in d])
    assert all(a<=c for a,b,c in check)
    assert len(vec)<150
    return dict(id=idx,name=axes,real=names,null=null,degree=[1]*14,vec=list(vec),rows=rows,mon=mon,check=check)
def source():
    data=graph();lines=[]
    for key in ('vec','rows','mon'):
        table=data[key]
        lines.append(f'static const int {key}[][{len(table[0])}]={{')
        lines.extend('{'+','.join(map(str,r))+'},'for r in table)
        lines.append('};')
    a=','.join('{'+','.join(map(str,data[k]))+'}'for k in ('id','name','degree','null'))
    lines.append('static const Graph G={'+str(len(data['vec']))+',52,14,'+a+',vec,rows,mon};')
    old=(ROOT/'src/v20singreal.cpp').read_text(encoding='utf8')
    raw=(ROOT/'src/v20cms_event.cpp').read_text(encoding='utf-8-sig')
    event,end=raw.split('// FINISH')
    text=old[:old.index('#include "v20singreal_tab.hpp"')]+'\n'.join(lines)+'\n'+event
    text+=old[old.index('template<class T> struct Projector'):old.index('template<class T> void run')]
    text=text.replace('const Graph&g;','const Graph&g;const Event<T>&evt;').replace(':g(G){',':g(G),evt(evt){')
    text=text.replace('        C sum;','        int obs=request>>10;request&=1023;\n        C sum;')
    text=text.replace('        return sum;','        return sum*evt.obs(l+10,obs);')
    text=text.replace('if((terms[h].m&mask)==mask)','if(((terms[h].m|15360)&mask)==mask)')
    text=text[:text.index('        T v=0,h=0,a=1/rt(T(3));')]+'''
        Vec u=Vec{T(5),T(7),T(11)}.unit();
        T v=polynomial(u);
        if(verify)loss+=ab(polynomial(u*T(-1))-v);
        return extra+v;
    }
};
'''
    return text.replace('&51','')+end
def build():
    WORK.mkdir(exist_ok=True,parents=True)
    cpp=WORK/'sphere.cpp';asm=WORK/'sphere.s'
    cpp.write_text(source(),encoding='utf8')
    subprocess.run(['g++','-O2','-march=native','-mprefer-vector-width=128','-std=gnu++17','-fno-tree-vectorize','-fno-math-errno',
                    str(cpp),'-S','-o',str(asm)],check=True)
    t=asm.read_text(encoding='utf8')
    for a,b in [('movaps','movups'),('movapd','movupd'),('movdqa','movdqu')]:t=t.replace(a,b)
    asm.write_text(t,encoding='utf8')
    subprocess.run(['g++',str(asm),'-shared','-static','-lquadmath','-o',str(DLL)],check=True)
@lru_cache(None)
def lib():
    if not DLL.exists()or any((ROOT/'src'/f).stat().st_mtime>DLL.stat().st_mtime for f in ('v20singreal.cpp','v20cms_event.cpp','v20cms_sphere.py','v20singreal_gen.py')):build()
    f=ct.CDLL(str(DLL))
    dp=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
    f.csphere.argtypes=[ct.c_int,dp,dp,ct.c_int,ct.c_double];f.csphere.restype=None
    return f
def sphere(p,x,prec=0,tol=0,raw=None,chart=False):
    """p shape (n,4,4), x=gluon energy, raw for an unprojected list of K directions.
    Columns H5global / dx, arithmetic residual, un-subtracted real, subtraction, precision.
    """
    n=len(p);points=np.zeros((n,20));points[:,:(5 if chart else 16)]=p.reshape(n,-1);points[:,16]=x
    if raw is not None:points[:,17:]=raw
    ans=np.empty((n,5))
    lib().csphere(n,points,ans,prec+4*int(raw is not None)+8*int(chart),tol)
    return ans
def main_chart(u,energy=0):
    """Global recoil energy integrated separately, fully symmetrised detector weight."""
    g,t,v,l,h,x=u.T
    r=1-g*g;a=r*t/2;b=r*(1-t/2)
    p=g*np.sqrt((1+r)*(1+a-b)*(1-a+b))/2
    c=np.cos(v*np.pi/2);d=np.cos(l*np.pi/2);q=np.cos(h*np.pi)
    j=16*a*b*r*g*p*(np.pi/2)**2*np.sin(np.pi*v/2)*np.sin(np.pi*l/2)
    if energy==1:
        j*=np.pi*np.sin(x*np.pi)/2;x=np.sin(x*np.pi/2)**2
    if energy==2:
        j*=2*x;x=x*x
    if energy==3:
        j*=3*x*x;x=x**3
    return np.column_stack((g,t/2,c,d,q)),x,j
def h5(n,energy=1,kind='GL',repair=1.e-7):
    tic=time.time();peak=0.;mx=0.;rescued=0;totals=[]
    if isinstance(n,int):n=(n,)*6
    for u,w in grid(n,kind,step=512):
        p,x,j=main_chart(u,energy);q=sphere(p,x,chart=True)
        alarm=(~np.isfinite(q).all(axis=1))|(q[:,1]*j>repair)
        if alarm.any():
            q[alarm]=sphere(p[alarm],x[alarm],prec=2,chart=True)
            rescued+=int(alarm.sum())
        if not np.isfinite(q).all()or (q[:,1]*j>repair).any():raise ArithmeticError('unresolved H5 geometry')
        y=j*q[:,0];r=j*q[:,1];peak=max(peak,float(abs(y).max()));mx=max(mx,float(r.max()))
        totals.append([w@y,w@r,w@j])
    H,e,m=map(float,np.sum(totals,axis=0))
    return dict(orders=n,energy=energy,kind=kind,H5global=H,phase=m,peak=peak,rescued=rescued,max_residual=mx,weighted_residual=e,seconds=time.time()-tic)
if __name__=='__main__':
    guard()
    rows=[]
    for n in (3,4,5):
        for e in (1,2):
            a=h5(n,e);rows.append(a);save('_sphere',rows);print(a,flush=True)
