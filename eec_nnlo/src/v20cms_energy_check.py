"""Independent derivative-free contraction of the exact angular coefficients and endpoint checks."""
from v20cms_dilog import read,m,val,mp
from v20cms import *
from v20cms_sphere import sphere
def direct(T,x):
    mp.dps=58
    x=m(x)
    rat=lambda r:val(r.n,x)/val(r.d,x)
    s=rat(T.constant)
    for i,R in T.singles.items():
        if T.null[i]:continue
        a,v=T.m[i];t=x*mp.sqrt(sum(m(c)**2 for c in v))
        s+=rat(R)*mp.atanh(t/val(a,x))/t
    for (i,j),(r,_,_)in T.pairs.items():
        D=val(T.D(i,j),x)
        a,b=val(T.m[i][0],x),val(T.m[j][0],x)
        d,e=val(T.d[i],x),val(T.d[j],x)
        if T.null[i]and T.null[j]:J=mp.log(D/(2*a*b))/D
        elif T.null[i]or T.null[j]:J=mp.log(D/mp.sqrt((a*a if T.null[i]else d)*(b*b if T.null[j]else e)))/D
        else:
            w=mp.sqrt(D*D-d*e)
            J=mp.log((D+w)/mp.sqrt(d*e))/w
        s+=rat(r)*J
    return s+m(T.G*T.W)*mp.log(m(T.cross))*(1-x)**3/(8*x)
def verify():
    T=read();point=np.array(T.p,dtype='float64')
    rows=[]
    for x in [.002,.1,.12,.37,.79,.995]:
        ref=direct(T,x)
        v=sphere(point[None],x,prec=2)[0,0]
        rows.append(dict(x=x,reference=mp.nstr(ref,35),value=float(v),gap=abs(float(ref)-v)))
    print(rows,flush=True)
    logs=json.loads((RES/'v20cms_dilog.json').read_text(encoding='utf8'))
    ans=float(logs[-1]['total']);moms=[]
    for n in [12,24,48,96]:
        t,w=leg(n);x=np.sin(np.pi*t/2)**2
        a=sphere(np.tile(point,(n,1,1)),x,tol=1e-9)
        y=(np.pi/2*np.sin(np.pi*t)*w)@a[:,0]
        moms.append(dict(order=n,sphere=float(y),exact_dilog=ans,gap=float(y-ans),peak_residual=float(max(a[:,1]))))
        print(moms[-1],flush=True)
    exactq=[]
    for n in (24,48,96):
        mp.dps=58
        nodes,weights=mp.gauss_quadrature(n,"legendre")
        y=mp.fsum(weights[i]*mp.pi*mp.sin(mp.pi*(1+nodes[i])/2)/4*direct(T,mp.sin(mp.pi*(1+nodes[i])/4)**2) for i in range(n))
        gap=y-mp.mpf(logs[-1]['total'])
        exactq.append(dict(order=n,value=mp.nstr(y,42),gap=mp.nstr(gap,8)))
        print('exact coefficients',exactq[-1],flush=True)
    save('_energy_check',dict(samples=rows,radial=moms,exact_coefficients=exactq))
if __name__=='__main__':
    guard();verify()
