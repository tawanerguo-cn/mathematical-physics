"""Project new counterterms by hard Dalitz DE; separate Cauchy check from old basis."""
from v15forest import *
from v11residual import pts,np,mp,series,projection,parts
def archive():return json.loads((root/'results/v15forest.json').read_text())
@lru_cache(None)
def function():
    data=archive()
    t=s.symbols('t0:5')
    def fold(row):
        p=[s.sympify(x) for x in row]
        return [sum(p[i]*t[j-i]for i in range(j+1))for j in range(5)]
    v=data['blocks']
    expr=[]
    for key in ['RR_double','RR_minus_I4']:
        for row in v[key][:5]:expr+=fold(row)
    for row in v['connected']:expr.append(t[0]*s.sympify(row[-1]))
    return s.lambdify((H,A,B,Z,V,T,*t),expr,'mpmath',cse=True)
def dalitz(z,step):
    fn=function()
    total=[mp.zero]*56
    z=mp.mpf(str(z))
    zeta=[mp.zeta(i)for i in range(2,5)]
    for i in range(-4*step,4*step+1):
        v=mp.mpf(i)/step;d=mp.exp(-mp.pi*mp.sinh(v))
        t=1/(1+d);u=d/(1+d);den=u+(1-z)*t
        h=z*t*u/den;j=(1-z)*t/den
        fac=mp.pi*mp.cosh(v)*t*u/step*(t*u)**2/(2*den**3)
        m=-mp.log(h*j*u)
        z2,z3,z4=zeta
        M=[1,m,(m*m-z2)/2,m**3/6-m*z2/2-z3/3,m**4/24-z2*m*m/4-m*z3/3+z4/16]
        for H0,A0,B0 in [(h,j,u),(j,u,h),(u,h,j)]:
            p=2*H0/(A0*B0)+A0/B0+B0/A0;q=-2-A0/B0-B0/A0
            tree=[p*M[k]+(q*M[k-1] if k else 0) for k in range(5)]
            a=fn(mp.log(H0),mp.log(A0),mp.log(B0),*zeta,*tree)
            for k,w in enumerate(a):total[k]+=fac*w
    return np.array(total,float)
def shift(z,e):
    b=-e;q,g,p,r,t,d,v=parts(b)
    moment=projection(z,e)
    l=moment((0,0,0));h=moment((1,0,0));a=moment((0,1,0))
    k=mp.exp(-mp.euler*b)/mp.gamma(1+b)
    Y=mp.beta(b,b)*b/2;G=mp.pi*b/mp.sinpi(b)
    jq=r-q;ja=(t-r)/2;jg=d-g;jf=v-p
    change=[-4*h*jq,-4*h*ja-2*(a-h)*jq,-2*(a-h)*ja-2*a*jg,0,-2*a*jf]
    inner=[0,Y*G*(b-3)/2-q,(Y*G*(-mp.mpf(11)/6)-g)/2,Y*G*(1-1/(3*(1+b)))-p,0]
    inner[4]=-inner[3]/2
    return [k*k*(b*(c+l*i)+l*2*n*Y*(Y-1))for c,i,n in zip(change,inner,[2,0,1,0,0])]
def run(z):
    mp.dps=43
    a=dalitz(z,16);d=dalitz(z,28)
    rr=d[:25].reshape(5,5);diff=d[25:50].reshape(5,5);change=d[50:]
    corr=series(lambda e:shift(mp.mpf(str(z)),e),20,'.013')
    old=pts('v10match')[z]['colors']
    box=corr+np.array([old[c]['extension'] for c in names[:5]],float)
    pair=pts('v12angles')[z];vv=np.array(pair['VV']);rv=np.array(pair['rv_plus_insertion'])
    chk=vv[:5]+rv[:5]+diff[:,:4]
    real=np.array(pts('v12finite')[z]['real3'])
    def err(q,x):return float(np.max(abs(q-x)/(1+abs(x))))
    errors=dict(DE=err(a,d),cauchy=err(box,rr),RR_poles=err(diff[:,:4],np.array(pair['rr_minus_insertion'])[:5]),closure=float(np.max(abs(chk)/(1+abs(vv[:5])))),finite=err(diff[:,4],(real+change)[:5]),noFff=abs(float(real[-1]+change[-1])))
    print(z,errors,flush=True)
    return dict(RR_double=rr.tolist(),RR_minus_I4=diff.tolist(),shift_from_min=change.tolist(),errors=errors)
if __name__=='__main__':
    from multiprocessing import Pool
    function()
    zs=sorted(pts('v12angles'))
    with Pool(4) as pool:rows=pool.map(run,zs)
    (root/'results/v15angles.json').write_text(json.dumps(dict(scope='CDR Born dz. Counterterms only. First two tables five colors. shift_from_min includes Fff.',powers=list(range(-4,1)),colors=names,points=dict(zip(zs,rows))),indent=1)+'\n')
