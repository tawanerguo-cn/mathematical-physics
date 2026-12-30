"""Tensor-product subtraction and Laurent integrand of the Born-normalized RR C parameter."""
from v18face import *
from mpmath import mp
from itertools import product
def real(x):return mp.mpf(str(x))
colors=('FAA','FAf','FFA','FFF','FFf','S')
def sample(sec,point,test=lambda z:6*z*(1-z)):
    logs=np.log(point[:6]);z=point[-1]
    co=tuple(np.cos(np.pi*np.array(point[6:8])))
    lab=sec[-1]
    R=[j for j,l in enumerate(lab)if l in (0,1,3,4,7)]
    vals=[]
    for bits in product((0,1),repeat=len(R)):
        axes=[i for i,b in zip(R,bits) if b]
        for j,g in enumerate([0,z,1]):
            q=face(sec,axes,logs,(*co,2*g-1),None,test)
            if not q:continue
            for w,p,F in ([q] if callable(test)else q):
                if not F:continue
                vals.append((j,axes,real(w),real(p),[(c,k,real(v))for (c,k),v in F.items()]))
    v=real(z);Q=list(map(real,point[:6]))
    M=[load_rate[l]for l in lab]
    def result(b):
        h=1+b
        norm=mp.exp(-3*mp.euler*b)/h/mp.gamma(h)**3
        norm*=mp.pi**2/mp.beta(.5,b+.5)**2*mp.fprod((1-real(x)**2)**b for x in co)
        G=(v*(1-v))**(b-1)/mp.beta(b,b)
        g=[mp.mpf('.5')-(1-v)*G,G,mp.mpf('.5')-v*G]
        w=[x**(b*m-1)for x,m in zip(Q,M)]
        out={c:mp.zero for c in colors}
        for j,axes,a,p,F in vals:
            f=norm*g[j]*a*mp.exp(b*p)*mp.fprod(1/(b*M[i])-x if i in axes else x for i,x in enumerate(w))
            for c,k,y in F:out[c]+=f*y*(-b)**k
        return out
    return result
def circle(f,n,r):
    X=[mp.mpf(r)*mp.expjpi(mp.mpf(2*i)/n)for i in range(n)]
    Z=[f(x)for x in X]
    return {c:[mp.fsum(z[c]*x**j for x,z in zip(X,Z)).real/n for j in range(4,-1,-1)]for c in colors}
def run():
    mp.dps=42
    point=[.43,.53,.46,.56,.42,.34,.39,.61,.65]
    out=[]
    for i in (1,5,17):
        f=sample(list(sectors())[i],point)
        a=circle(f,24,'.019');b=circle(f,34,'.012')
        err=max(abs(x-y)/(1+abs(y))for c in colors for x,y in zip(a[c],b[c]))
        print(i,mp.nstr(err,4),[float(x)for x in b['FAA']],flush=True)
        assert err<mp.mpf('1.e-14')
        out.append(dict(sector=i,point=point,scaled=err,values=b))
    (root/'results/v18tensor.json').write_text(json.dumps(dict(scope='local subtracted integrand, C weight only, NOT an integral. b^-4 to finite',samples=out),default=str,indent=1)+'\n')
if __name__=='__main__':run()
