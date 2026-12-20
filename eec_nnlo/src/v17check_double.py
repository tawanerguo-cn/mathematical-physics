"""All-color bare RR epsilon^-2 prediction as an analytic Frobenius series.
The integrated v15 projection and NLO matching are inputs. No z fit, no quadrature.
"""
from v17check import s, R, A, B, H, load, mp, root, names, json, lru_cache
from amplitude_gpl import BASIS, A as connection
from nlo import components, identical
import itertools
a,b,h,aa,bb,hh,X,Y,W,Z2=s.symbols('a b h aa bb hh X Y W Z2')
arg=(a,b,h,aa,bb,hh,A,B,H,X,Y,W)
def hard():
    # ibp_vv.antenna_h0; X,Y,W are symmetric R(a,b), R(b,h), R(h,a)
    t=a/b+b/a+2*h/(a*b)
    l=(-4+7*Z2-X-(A*A+B*B)/2)*t+1
    r=(-4+7*Z2/2-W-Y-H*H/2)*t+2*h/hh+2*H*(2*h/hh+h*h/hh**2)
    for x,y,logx,xc,yc,d in ((a,b,A,aa,bb,W),(b,a,B,bb,aa,Y)):
        l+=(h+y)/(2*x)-x/(2*yc)+logx*(2-x*y/(2*xc**2)+2*(x-y)/xc)
        r+=-(h+y)/(2*x)+h/(2*yc)+logx/2*(h*x/xc**2+(4*h+x)/xc)+d*(2*h+x)/y
    return 2*r,l-r
@lru_cache(None)
def expressions():
    v=load('v15forest')['blocks']['RR_double']
    p=a/b+b/a+2*h/(a*b)
    q=-a/b-b/a-2
    m=-(A+B+H)
    ts=(p,q+m*p,p*(m*m-Z2)/2+q*m)
    acc=[sum(s.sympify(t,locals={'A':A,'B':B,'H':H,'Z2':Z2})*u for t,u in zip(row,ts[::-1])) for row in v[:5]]
    vf,va=hard()
    ff=vf+p*(H**2+7-5*Z2)
    fa=va+p*((A*A+B*B-H*H)/2+R(67,18)-5*Z2/2)
    nf=-R(10,9)*p
    return [s.expand(t-u) for t,u in zip(acc,(2*ff,2*(ff+fa),2*fa,4*nf,0))]
@lru_cache(None)
def terms():
    # i,j,k attach the qqg edges a,b,h to the three detector coordinates x,y,w.
    out=[]
    for color,expr in enumerate(expressions()):
        for mon in s.Add.make_args(expr):
            powers=mon.as_powers_dict()
            e=tuple(int(powers[v]) for v in arg)
            c=s.cancel(mon/s.prod(x**p for x,p in zip(arg,e)))
            assert c.free_symbols <= {Z2}
            for i,j,k in itertools.permutations(range(3)):
                a0=[0]*3
                b0=[0]*3
                for l,q in enumerate((i,j,k)):
                    a0[q]=e[l];b0[q]=e[l+3]
                x,y,w=a0;u,v,t=b0
                den=(2+x+y+t,2+w+x+v,-3-x-y-u-v,u)
                assert den[0]>=0
                def d(m,n):return {(0,1):3,(1,2):4,(0,2):5}[tuple(sorted([m,n]))]
                indices=(i,j,k,d(i,j),d(j,k),d(k,i))
                j0=BASIS.index(tuple(sorted(q for p,q in zip(e[6:],indices) for _ in range(p))))
                out.append((color,den,j0,x,y,c/2))
    return out
def external(z):
    ff,fa,nf=components(z);x=identical(z)
    return [2*ff-4*x,2*(ff+fa+3*x),2*(fa-x),4*nf,0]
def series(z,n):
    z=mp.mpf(z)
    if not 0<z<1:raise ValueError('open interval')
    T=1/(1+mp.sqrt(1-z))
    r=(mp.zero,mp.one,1/z,1+mp.j*mp.sqrt(1/z-1),1-mp.j*mp.sqrt(1/z-1))
    l=1+max(j for _,_,j,*_ in terms())
    rows=[c for c in connection if c[0]<l]
    nz=[c for c in rows if c[2]]
    zero=[c for c in rows if not c[2]]
    init=[mp.log(z),mp.log1p(-z),0,mp.log(z)*mp.log1p(-z)+mp.zeta(2),0,0]
    scale=[[mp.zero]*l for _ in range(3)]
    scale[0]=[mp.fprod(init[t] for t in mon) for mon in BASIS[:l]]
    for k in range(1,3):
        for i,j,_,v in zero:scale[k][i]+=v*scale[k-1][j]/k
    coef=[scale]
    # F(t) = sum_(n,k) C[n,k] t^n log^k(t), starting with the regularized boundary.
    geo=[[[mp.zero]*l for k in range(3)] for _ in r]
    for m in range(1,n+1):
        rhs=[[mp.zero]*l for _ in range(3)]
        for k in range(2,-1,-1):
            for b in range(1,5):
                geo[b][k]=[(x+y)/r[b] for x,y in zip(geo[b][k],scale[k])]
            for i,j,b,v in nz:rhs[k][i]-=v*geo[b][k][j]
            if k<2:rhs[k]=[x-(k+1)*y for x,y in zip(rhs[k],rhs[k+1])]
            # The connection at t=0 strictly lowers weight.
            for i,j,_,v in zero:rhs[k][i]+=v*rhs[k][j]/m
            rhs[k]=[x/m for x in rhs[k]]
        coef.append(rhs);scale=rhs
    # Precontract integrals with the pure series, then sum rational Taylor factors.
    Tlog=mp.log(T)
    J=[]
    for j in range(1,n+2):
        a=T**j/j;b=(Tlog-1/mp.mpf(j))*a;c=Tlog**2*a-2*b/j
        J.append((a,b,c))
    @lru_cache(None)
    def rational(key):
        m,h,q,t=key
        # (1-t)^h (1-zt)^q (1-2zt+zt^2)^t, recurrent convolutions
        a=[mp.one]+[mp.zero]*(n-m)
        for power,poly in [(h,[-1]),(q,[-z]),(t,[-2*z,z])]:
            for _ in range(abs(power)):
                for j in (range(1,len(a)) if power<0 else range(len(a)-1,0,-1)):
                    for i,x in enumerate(poly,1):
                        if j>=i:a[j]+=(1 if power>0 else -1)*x*a[j-i]
        return [mp.zero]*m+a
    @lru_cache(None)
    def convolve(j):
        return [mp.fsum(coef[i][k][j].real*J[m+i][k] for i in range(n+1-m) for k in range(3)) for m in range(n+1)]
    @lru_cache(None)
    def integral(key,j):
        return mp.fdot(rational(key),convolve(j))
    @lru_cache(None)
    def const(c):
        return mp.mpf(str(c.subs(Z2,s.zeta(2)).evalf(mp.dps+3)))
    res=external(z)
    for color,key,j,x,y,c in terms():
        res[color]+=z**x*(1-z)**y*const(c)*integral(key,j)
    return res
def run():
    mp.dps=40
    out={}
    for x,t in sorted(load('v12angles')['points'].items(),key=lambda t:float(t[0])):
        ratio=1/(1+mp.sqrt(1-mp.mpf(x)))
        n=int(mp.ceil(-mp.log(10)*16/mp.log(ratio)))
        m=n*3//2
        coarse=series(x,n)
        final=series(x,m)
        ref=[row[2] for row in t['RR'][:5]]
        def err(vals):
            return float(max(abs(y-u)/(1+abs(y)) for y,u in zip(final,vals)))
        print(x,n,m,err(coarse),err(ref),flush=True)
        assert max(err(coarse),err(ref))<5e-10
        out[x]=dict(value=[mp.nstr(y,19) for y in final]+['0','0'],orders=[n,m],scaled_change=err(coarse),scaled_comparison=err(ref))
    return dict(scope='Born CDR dz bare RR epsilon^-2 from v15 counterterm and NLO; no phase-space quadrature. Not finite C.',colors=names,points=out)
if __name__=='__main__':
    (root/'results/v17check_double.json').write_text(json.dumps(run(),indent=1)+'\n')
