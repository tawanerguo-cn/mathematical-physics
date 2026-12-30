"""Numerical checks of compact monodromy and independent all-colour group-625 tests."""
from v20rfseven_guard import install
if __name__=='__main__':install(920)
import v20rhardgen_eval as H
import v20rhardgen_rec as Rec
import v20rhardgen625 as Z
from v20rhardgen import *
from mpmath import mp
import sympy as sy
from time import monotonic
def contour():
    cases=(3,29,189,191,253,258,401,612,625,628)
    worst=mp.mpf(0);worstval=mp.mpf(0);num=0;count=0
    for i in cases:
        pl=match(data()[i]['masks'])
        for j,kr in enumerate(kernels(pl)):
            S=H.Sector(i,j,0)
            q=[S.path(h,mp.mpf('0.413')+h*mp.mpf('.01'))[0]for h in range(pl['d'])]
            b=mp.mpf('0.035')+mp.mpf('.029')*1j
            xi=[mp.mpf(u+1)/10**6 for u in range(10)]
            x=mp.mpf('4e-10')*1j
            w,a=S(q,xi,b,x)
            assert a<mp.mpf('1e-50')*abs(w)
            for h,s in enumerate(S.slope):
                if not s:continue
                z=q.copy();z[h]+=2*mp.pi*1j
                v,y=S(z,xi,b,x)
                err=abs(v/w-mp.exp(2j*mp.pi*int(s)*b))
                worst=max(worst,err);num+=1
            T=block(pl,kr,*sample(pl));L,R=kr['l'],kr['r']
            lam=Q(23,5)-pl['k'];y=mp.mpf('0.0002')
            f=Rec.jet(T,L,R,lam,22)
            def conv(U):return [conv(r)for r in U]if isinstance(U,(list,tuple))else H.mpq(Q(U))
            a0,tail=H.normalized(conv(T),L,R,H.mpq(lam),y,32)
            val=sum(H.mpq(c)*y**k for k,c in enumerate(f.coeffs()))
            worstval=max(worstval,abs(val-a0)+tail);count+=1
    assert worst<mp.mpf('1e-53') and worstval<mp.mpf('1e-45'),(worst,worstval)
    return dict(masks=cases,axes=num,monodromy_error=mp.nstr(worst,14),normalizations=count,jet_error=mp.nstr(worstval,14))
def rational625(n):
    return Q(-81,320)if not n else Q(81*(-1)**(n+1),2*(n+1)*(n+3)*(n+4)*(n+5))
def compact625(z):
    def S(j):return (-mp.log1p(-z)-sum(z**h/h for h in range(1,j)))/z**j
    def T(j):
        direct=mp.polylog(2,z)+mp.log1p(-z)**2/2-sum(z**h*mp.harmonic(h)/h for h in range(1,j))
        return direct/z**j+sum((S(j)-S(k))/(k-j)for k in range(j+1,6))
    return (9*(6*T(3)-11*S(3)-24*T(4)+41*S(4))+mp.mpf('13.5')*(12*T(5)-19*S(5)))/64
def angle625(z):
    def q(x):
        if x<mp.mpf('.001'):
            return sum(H.mpq(rational625(n))*x**n for n in range(28))
        y=[mp.log1p(x)/x]
        for h in range(1,5):y.append((mp.mpf(1)/h-y[-1])/x)
        return mp.mpf(27)/64-mp.mpf(27)/16*(y[0]-6*y[2]+8*y[3]-3*y[4])
    return mp.quad(lambda v:v**2*(1-v)**2*q(z*v/(1-z*v))/(1-z*v)**3,[0,.5,.9,1])/2
def check625():
    import v20rhard_eval as old
    import v20rhardall_solve as W
    ans,T,table=Z.reconstruct()
    assert json.loads(json.dumps(ans))==json.loads((results/'v20rhardgen625.json').read_text(encoding='utf8'))
    coeffs=list(Z.coefficients(table,24))
    v=Z.Poly([1]);w=Z.Poly([1])
    for n,row in enumerate(coeffs):
        assert row=={'0':str(rational625(n))}
        if n<=4:
            P,D,_=table[min(n,2)]
            top=1 if n<2 else 0
            q=Z.series(v*Z.eval_at(P,n),w*Z.eval_at(D,n),top)
            alt=old.solve(625,(13,13,15,15),T,n,col=2,top=top)
            for i in set(q)|set(alt['b']):assert not sy.expand(sy.sympify(q.get(i,0))-sy.sympify(alt['b'].get(i,0)))
            print('625 x',n,top,q,flush=True)
        v*=-Z.Poly([1+n,2])*Z.Poly([n,-3])
        w*=Z.Poly([1+n,5])*Z.Poly([n,-2])
        H0=sy.harmonic(n+5)
        exact=9*(6*H0-11)/(64*(n+3))+27*(12*H0-19)/(128*(n+5))-9*(24*H0-41)/(64*(n+4))
        alt=W.physical(n,dict(enumerate(coeffs)))
        assert sy.sympify(alt['0'])==exact
    points=[]
    for f in ('.02','.35','.75','.98'):
        z=mp.mpf(f);v=compact625(z);delta=abs(v-angle625(z))
        assert delta<mp.mpf('1e-49')
        points.append(dict(z=f,value=mp.nstr(v,45),abs_error=mp.nstr(delta,12)))
    return dict(all_x_series=len(coeffs),all_z_series=len(coeffs),positive_ray_terms=[2,2,1,1,1],angle=points)
if __name__=='__main__':
    mp.dps=73
    C=contour()
    print(C,flush=True)
    D=check625()
    save(results/'v20rhardgen_contour.json',dict(contour=C,full625=D))
    print(D,flush=True)
