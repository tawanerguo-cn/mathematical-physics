"""Exact d-dimensional trace comparison and independent fixed-point quadratures."""
from itertools import combinations
from pathlib import Path
import json,subprocess
import mpmath as mp
import sympy as s
import v4f_trace as tr
from v4b_tree import rows
from v4f_run import build,RES,GRID
from v4f_pp import pp
from v4f_hpl import pp_closed
from ibp_three import tree
from ibp_pp import pp as joined

def compare():
    # Match independent Clifford engines before angular integration, denominator by denominator.
    x=(tr.a,tr.b,tr.c,tr.d,tr.e,tr.f)
    den={}
    for tag,m,n,P in rows():
        if tag<3:continue
        v=sum(s.Rational(int(q.p),int(q.q))*s.prod(w**int(i) for w,i in zip(x,h)) for h,q in P.terms())
        den[tag,m]=den.get((tag,m),0)+v*tr.D**n
    for i in range(2):
        for j in range(2):
            key=3,tuple(sorted((12,12,13+i,13+j)))
            den[key]-=tr.trace(True,i,j)
            key=4,tuple(sorted((12,6,13+i,7+7*j)))
            den[key]+=2*tr.trace(False,i,j)
    assert all(s.expand(v)==0 for v in den.values())
    # Compact direct CDR trace through first order including 1/h.
    A,B,u,X,Y=tr.A,tr.B,tr.u,tr.X,tr.Y
    S=1-A-B+u
    H=(A*B-u)*(A**-2+B**-2)
    z0=(H+(2*(2+u)*S+X**2+Y**2)/(A*B)-(X/B-Y/A)**2/u)/2
    z1=-H-1-(u*(S-1)+X*Y)/(A*B)
    W=s.expand(tr.direct())
    assert s.cancel(W.coeff(tr.eps,0)-z0)==0
    assert s.cancel(W.coeff(tr.eps,1)+z0-z1)==0
    return len(den)
def make_spin():
    # Compile the independent tree ansatz to the first two coefficients with raw spin divisor 4.
    x=(tr.a,tr.b,tr.c,tr.d,tr.e,tr.f)
    pairs=list(combinations(range(4),2))
    den={}
    for tag,m,n,P in rows():
        if tag<3:continue
        v=sum(s.Rational(int(q.p),int(q.q))*s.prod(w**int(i) for w,i in zip(x,h)) for h,q in P.terms())
        den[tag,m]=den.get((tag,m),0)+v*tr.D**n
    vals=[0]*4
    for (tag,m),p in den.items():
        g=s.prod(sum(w for w,(i,j) in zip(x,pairs) if a>>i&1 and a>>j&1) for a in m)
        for j in (0,1):vals[2*(tag-3)+j]+=s.expand(p).coeff(tr.eps,j)/g
    return s.lambdify(x,vals,'mpmath',cse=True)
def angle(spin,z,t,r,l):
    A=1-t;L=1-z*t;U=A*z*t/L;V=t-U;y=A*r/L;m=A*(1-r);g=z*t*y
    a,b=t-g,y-g
    Z=g*m/(a*b)
    K=t+y;d=t-y;v=mp.sqrt(K*K-4*g)
    def tuples(c):
        u=A*r*l
        B=U*(1-l)+(V+y)*l-2*mp.sqrt(U*V*(1-r)*l*(1-l))*c
        yield (1-A-B+u,g,B-g-u,A*r-u,m,u)
        B=(K-v*(1-2*l))/2
        X=d*(g*(K-2)+(K-2*g)*B)/(v*v)+mp.sqrt(4*m*g*(1-d*d/(v*v))*l*(1-l))*c
        Y=d-X
        yield (m,(B-g+X)/2,(B-g-X)/2,(K-B-g+Y)/2,(K-B-g-Y)/2,g)
        q=a*l;p=a*(1-l)
        Y=b*((1-Z)*l+Z*(1-l)+2*mp.sqrt(Z*(1-Z)*l*(1-l))*c)
        yield (g,Y,b-Y,q,p,m)
        yield (b-Y,g,Y,p,m,q)
        yield (b-Y,p,m,g,Y,q)
        yield (b-Y,m,p,Y,g,q)
    def fn(phi,i,j):
        q=list(tuples(mp.cos(phi)))[i]
        v=spin(*q)
        L=-2*mp.log(2*mp.sin(phi))
        if i<2:return q[-1]*(v[0] if not j else v[1]+(1+L)*v[0])
        return -[2,1,2,1][i-2]*(v[2] if not j else v[3]+L*v[2])/2
    return [mp.quad(lambda phi:fn(phi,i,j),[0,mp.pi/2,mp.pi])/mp.pi for i in range(6) for j in (0,1)]
def point_report():
    points=['0.5 0.6 0.4 0.15','0.3 0.4 0.7 0.5','0.8 0.2 0.3 0.9']
    exe=build('point')
    lines=subprocess.run([exe],input='\n'.join(points)+'\n',text=True,capture_output=True,check=True).stdout.splitlines()
    spin=make_spin()
    out={}
    for line,vals in zip(points,lines,strict=True):
        exact=angle(spin,*map(mp.mpf,line.split()))
        v=list(map(mp.mpf,vals.split()))
        out[line]={'raw_quad':list(map(str,exact)),'cpp':list(map(str,v)),
                   'max_scaled_abs_dev':str(max(abs(a-b)/(1+abs(a)) for a,b in zip(exact,v,strict=True)))}
    return out
def pp_check():
    out={}
    b=mp.mpf(2)/3
    for z in GRID:
        w=pp_closed(z)
        with mp.workdps(mp.mp.dps+10):p=pp(z)
        dev=max(abs(u-v) for u,v in zip(w,p))
        A=mp.taylor(lambda e:tree(z,e)[0],mp.mpf(0),2)
        a,x,y=joined(z)
        diffs=[w[0]+b*a,w[1]+b*A[1]-x,w[3]-b*b*a,w[4]+2*b*w[1]+b*b*A[1],w[5]+2*b*w[2]+b*b*A[2]-y]
        out[z]={'closed':list(map(str,w)),'vs_Gauss':str(dev),'max_abs_CT_residual':str(max(map(abs,diffs)))}
        print(z,mp.nstr(dev,4),mp.nstr(max(map(abs,diffs)),4),flush=True)
    return out
if __name__=='__main__':
    mp.mp.dps=30
    count=compare()
    pts=point_report()
    print(count,[v['max_scaled_abs_dev'] for v in pts.values()],flush=True)
    mp.mp.dps=43
    obj={'equal_symbolic_rows':count,'azimuth_order':'PS, SS, 12+14, 13, 23+34, 24. Each contains constant, epsilon coefficient.',
         'azimuth_z_t_r_lambda':pts,'pp_order':'tree[-1,0,1], RV[-2,-1,0], 43 dps against 53 dps Gauss moments','PP':pp_check()}
    (RES/'v4f_checks.json').write_text(json.dumps(obj,indent=2)+'\n')
