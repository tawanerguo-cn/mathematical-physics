"""Independent half-integer triangle and flatness checks on all ordered chains."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1single_x import *
import sympy as sp

def flat():
    from v20backm1rv_face import S as source
    assert all(v==source[k] for k,v in S.items()if k!=1)
    Y,t=sp.symbols('Y t')
    for G in chains():
        f=factors(Y,t)
        V=weighted(G,sp.Symbol('chi'))
        def conn(var):
            return sum((sp.Matrix(m)*sp.diff(g,var)/g for m,g in zip(V,f)),
                    sp.zeros(len(V[0])))
        a,c=conn(Y),conn(t)
        assert (a*c-c*a).applyfunc(sp.cancel).is_zero_matrix
        for k in G:
            if k!=1:assert sp.expand(p(k,Y,t)-sp.prod(g**e for g,e in zip(f,S[k])))==0
def check():
    mp.dps=37
    b=mp.mpf('.5');Y=mp.mpf('.43');t=mp.mpf('.39')
    delta=mp.mpf('1e-9')
    err,der,boundary=mp.zero,mp.zero,mp.zero
    for G in chains():
        d,a,c=abc(G,Y,t)
        # beta0=r^2 cos^2(phi), beta2=r^2 sin^2(phi). Perform phi first.
        def rad(x):
            y=1-x*x
            return 2*mp.pi*(x/mp.sqrt(d+a*x*x)if d else 1/mp.sqrt(a))/mp.sqrt(d+a+c*y)
        err=max(err,abs(triangle(G,b,Y,t)-mp.quad(rad,[0,1])))
        A=list(map(mp.matrix,system(G)))
        v=vector(G,b,Y,t)
        step=mp.mpf('1e-12')
        for i in range(2):
            def at(f,h):return f(G,b,Y+h*(i==0),t+h*(i==1))
            num=(at(vector,step)-at(vector,-step))/(2*step)
            u=1-Y;h=1-t
            df=((-1,1,0,0,-h,-t),(0,0,1,-1,Y,-Y))[i]
            ana=sum((a*v*(b*d/f)for a,d,f in zip(A,df,factors(Y,t))),mp.zeros(len(v),1))
            der=max(der,mp.norm(num-ana))
        reg=mp.expm(b*mp.log(delta)*(A[1]+A[2]))*tangent(G,b)
        boundary=max(boundary,mp.norm(reg-vector(G,b,delta,delta)))
    print('half-integer simplex / differential equation / tangent errors',
          *(mp.nstr(e,6)for e in (err,der,boundary)),flush=True)
    assert err<mp.mpf('1e-33')and der<mp.mpf('1e-20')and boundary<100*delta
if __name__=='__main__':
    check();flat()
    print('12 chains passed',flush=True)
