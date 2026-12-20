"""Independent gluon angular cuts, physical four-tree traces, and Born poles."""
from itertools import combinations
from math import log, sqrt, prod
import json
import numpy as np
from scipy.integrate import quad_vec
import v20nasoft as V

ROOT = V.ROOT
BORN = json.loads((ROOT/"data/v4b_tree.json").read_text(encoding="utf-8"))["rows"]


def tree(edges):
    # Physical traces at D=4, using the archived v4b_tree numerator.
    result = 0.
    for tag, power, den, terms in BORN:
        if tag!=3:
            continue
        p = sum(c*prod(e**n for e,n in zip(edges,ex) if n) for ex,c in terms)
        for mask in den:
            p = p/sum(x for x,(i,j) in zip(edges,combinations(range(4),2))
                      if (mask>>i)&1 and (mask>>j)&1)
        result = result + 4**power*p/128
    return result


def from_K_rest(edges):
    """Subtract common caps in K rest. Integrate energy and relative azimuth."""
    S,i,j,k,l,u = edges
    A,B = i+j,k+l
    res = np.zeros(2)
    for edge,a,b,c in ((S,A,B,-1),(u,u,u,-1),(i,A,u,.5),(j,A,u,.5),
                       (k,B,u,.5),(l,B,u,.5)):
        rho = u*edge/(a*b)
        for a0,b0 in [(a,b),(b,a)]:
            def f(x):
                y = rho+(1-2*rho)*x
                v = 2*sqrt(x*(1-x)*rho*(1-rho))
                delta = sqrt(rho**2+4*(1-rho)*x*x)
                r = v/(x+y+delta)
                h = y+x*a0/b0
                j = h+sqrt(max(0.,(h-v)*(h+v)))
                t = v/j
                L = log(j/(2*a0*rho))+2*log(1-r*t)
                return np.array([(rho/delta-1)/x,(-rho/delta*L-log(a0))/x])
            res += c*quad_vec(f,0,1,epsabs=1e-11,epsrel=1e-11)[0]
    return res


def sphere(z,x,h):
    """PP over uniform cos(theta); for each log use its own polar axis."""
    u = (1-x)*h
    y = (1-x-u)/(1-z*x)
    S = z*x*y
    A,B = x-S,y-S
    rho = u*S/(A*B)
    edges0 = [S,A/2,A/2,B/2,B/2,u]
    K0 = V.soft(*edges0)
    ph = np.cos(np.arange(5)*2*np.pi/5)
    out = np.zeros(2)
    for I,J in [(A,B),(B,A)]:
        def projection(t):
            v = (rho+(1-2*rho)*t
                 +2*sqrt(rho*(1-rho)*t*(1-t))*ph)
            edge = [S,t*I,(1-t)*I,J*v,J*(1-v),u]
            return u*np.mean(tree(edge))
        mid, end = projection(.5), projection(.75)
        def f(t):
            pol = mid+(end-mid)*(4*t-2)**2
            # Constant counted once across the two polar axes.
            return pol*(V.soft(S,t*I,(1-t)*I,J/2,J/2,u)-.5*K0)
        out += quad_vec(f,0,1,epsabs=3e-10,epsrel=1e-11)[0]
    return out*(x*y)**2/(2*(1-z*x))


def angular(z,x,h,t,mode):
    # Build all scalar products independently from the unsimplified circle.
    if mode=="PS":
        q = x
        e = 1-z
        w,v = q*h/e,(1-q)*h/z
        g = w*v
        D = 1-t*(w+z*(1-w)*(1-v))
        S,u = (1-t)*(1-g*t),g*t*t
        X = S/D
        a,b = t*(1+g)-(1-X),1-X
        A,B = a-u,b-u
        L = z*X*(a+b)-A
        N2 = L**2+4*X**2*u*z*(1-z)
        H = 2*z*X*(1-z)*(a+b)+(2*z-1)*L
        J = 4*z*(1-z)*S*(a*b-u)
        weight = 2*(1-g)*S**2/(q*(1-q)*D**3)
        def integrand(c):
            y = u*X*(H+sqrt(J)*c)/N2
            I = z*X*y
            K = y-u-I
            edges = (S,I,A-I,K,B-K,u)
            return weight*y*y*u*tree(edges)*V.soft(*edges),edges
        proj = V.value(V.ps(z,x,h,t),log(u))
    else:
        X,r = x,h
        Y = (1-X)/(1-z*X)
        g = z*X*Y
        S,u = (1-t)*(1-g*t),g*t*t
        a,b = t*(g+(1-g)*r),t*(1-(1-g)*r)
        A,B = a-u,b-u
        c1 = ((a-u)*(a+b)-2*(1-b)*u)/(t*(1-g)*A)
        c2 = ((b-u)*(a+b)-2*(1-a)*u)/(t*(1-g)*B)
        c3 = (X-Y)/(1-g)
        weight = 2*t**3*X*Y*(1-g)/(z*(1-z*X))
        def integrand(c):
            I = A*(1+c1*c3+sqrt((1-c1*c1)*(1-c3*c3))*c)/2
            K = B*(1+c2*c3-sqrt((1-c2*c2)*(1-c3*c3))*c)/2
            edges = (S,I,A-I,K,B-K,u)
            return weight*u*tree(edges)*V.soft(*edges),edges
        proj = V.ss(z,x,t,h)
    phi = np.pi*(np.arange(8192)+.5)/8192
    values,edges = integrand(np.cos(phi))
    ref = np.mean(values,axis=-1)
    return proj,ref,tuple(np.broadcast_to(p,phi.shape)[3023] for p in edges)


def poles(z,mode):
    """Massless three-leg cut with the integrated P_g->qq splitting."""
    def integrand(v):
        x = (1-v)*(1+v)
        y = v*v/(1-z*x)
        j = (1-z)*x/(1-z*x)
        S,A,B = (j,z*x*y,v*v) if mode=="PS" else (z*x*y,j,v*v)
        H = (x*x+(2-x-y if mode=="PS" else y)**2)/(A*B)
        m = 2*v*H*(x*y)**2/(1-z*x)*(1 if mode=="PS" else .5)
        a,b,s = log(A),log(B),log(S)
        return m*np.array([[0.,4/3,4/3*(a+b-s)-26/9],
                           [-4/3,13/9,2/3*(a*a+a*b+b*b-s*(a+b))-13/18*(a+b)
                            +71/54-2*V.Z2/3]])
    return quad_vec(integrand,0,1,epsabs=1e-11,epsrel=1e-12,norm="max")[0]


def scaled(a,b):
    return float(np.max(abs(a-b)/(1+abs(b))))


def run():
    with np.errstate(divide="raise",invalid="raise"):
        out = {"PS":[],"SS":[],"PP":[],"gluon":[]}
        for z,x,h,t in [(.13,.36,.14,.62),(.5,.29,.43,.58),(.88,.21,.33,.47)]:
            for mode in ["PS","SS"]:
                a,b,edges = angular(z,x,h,t,mode)
                out[mode].append(scaled(a,b))
                out["gluon"].append(scaled(V.soft(*edges),from_K_rest(edges)))
        for z,x,h in [(.25,.41,.16),(.5,.38,.54),(.92,.37,.31)]:
            a = V.value(V.pp(z,x,h),log((1-x)*h))
            out["PP"].append(scaled(a,sphere(z,x,h)))
        path = ROOT/"results/v20nasoft.json"
        half = (json.loads(path.read_text(encoding="utf-8"))["samples"][-1]["values"]
                if path.exists() else V.evaluate(.5,50,4))
        out["poles_0.5"] = {s:poles(.5,s).tolist() for s in ("PP","PS")}
        out["pole_scaled"] = {}
        for z in (.13,.5,.88):
            f = half if z==.5 else V.evaluate(z,24,3)
            errs = {s:scaled(np.array(f[s])[:,:3],poles(z,s)) for s in ("PP","PS")}
            assert max(errs.values()) < (1e-9 if z==.5 else 3e-5)
            out["pole_scaled"][str(z)] = errs
    print(json.dumps(out,indent=2))
    assert max(max(out[k]) for k in ("PP","PS","SS","gluon"))<2e-8
    (ROOT/"results/v20nasoft_check.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    run()
