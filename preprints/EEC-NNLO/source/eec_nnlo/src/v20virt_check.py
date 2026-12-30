"""Check the finite local residues against the full four-leg interference.
The phase-space measure and observable are external to both sides.
"""
from pathlib import Path
import subprocess, itertools, time, json
from mpmath import mp
from ibp_vv import antenna_h0
root=Path(__file__).resolve().parents[1]
work=root/'build/v20virt'
def run(s,verbose=False,fast=False):
    p=work/('extended.exe' if fast else 'quad.exe')
    data=''.join(' '.join(mp.nstr(x,38)for x in v)+'\n'for v in s)
    raw=subprocess.check_output([str(p)]+(['v'] if verbose else []),input=data,text=True,cwd=work)
    return [list(map(mp.mpf,r.split()))for r in raw.splitlines()]
def samples():
    w=[mp.mpf(x) for x in ['.27','.29','.44']]
    return w
def full(s):
    a,b,c,d,e,f=s;return [[0,a,b,c],[a,0,d,e],[b,d,0,f],[c,e,f,0]]
def triplet(t):
    return [(t[0],t[1],t[2]),(t[1],t[0],t[2]),(t[2],t[0],t[1])]
def colors(fn):
    a=fn(1,0,0);c=fn(0,1,0);f=fn(0,0,1)
    return [a,fn(1,1,0)-a-c,c,fn(1,0,1)-a-f,fn(0,1,1)-c-f,f]
def setup(h,a,b):
    l,m,n=map(mp.log,(h,a,b))
    t=2*h/(a*b)+a/b+b/a
    F0,A0=antenna_h0(a,b,h)
    Z=mp.zeta(2)
    qv=mp.mpf(13)/2-6*Z;gv=mp.mpf(67)/9-6*Z;pv=-mp.mpf(23)/9
    def fun(F,N,f):
        F,N,f=map(mp.mpf,(F,N,f))
        core=(F*F0+N*A0)/t+((2*F-N)*l*l+N*(m*m+n*n)+(2*F+N)*Z)/2
        wg=core+2*(qv*F+gv*N+pv*f)
        wd=core+4*qv*F
        return wg,wd
    return t,fun
def soft(s,leg=3):
    Y=full(s)
    K=[i for i in range(4) if i!=leg]
    out=mp.matrix(6,1);Sig=sum(Y[i][j] for i,j in itertools.combinations(K,2))
    for g in K:
        a,b=[i for i in K if i!=g]
        t,fun=setup(Y[a][b]/Sig,Y[a][g]/Sig,Y[b][g]/Sig)
        for i,j in itertools.combinations(K,2):
            v=Y[i][j]/Sig;u=Y[i][leg]/Sig;w=Y[j][leg]/Sig
            l=mp.log(u/v);m=mp.log(w/v)
            def c(F,N,f):
                return (N if g in (i,j) else 2*F-N)*(fun(F,N,f)[0]+N*(3*mp.zeta(2)-l*m))
            out+=mp.matrix(colors(c))*(v*t/(2*u*w))
    return list(out)
def col(t,x,s):
    # s=s_ab; fractional orientation x is label averaged
    Z=mp.zeta(2);lt=mp.log(s)
    def term(h,a,b,g):
        tree,fn=setup(h,a,b)
        lh,la,lb=map(mp.log,(h,a,b))
        def c(F,N,f):
            F,N,f=map(mp.mpf,(F,N,f))
            wg,d=fn(F,N,f)
            X=x*(1-x);L=mp.log(x);M=mp.log1p(-x)
            ug=N*(la+lb)/2
            P=M+L
            o=mp.polylog(2,1-1/x)
            r=mp.polylog(2,1-1/(1-x))
            kg=N*(1/X-2+X)*(wg+ug*P+N*(3*Z+L*M-P*lt))+N*(N-2*f)/6
            beta=(11*N-4*f)/3
            kp=f*(1-2*X)*(d+ug*P+(2*F-N)*4*Z+N*(o+r+(L*L+M*M)/2-P*lt)
                  +(3*F-beta)*(lt-2)+N-2*F+(N+4*f)/9)
            def quark(x,L,M,o,r):
                v=(2*F-N)*lh+N*la
                p=2/(1-x)-1-x
                return (p*(F*wg+v*((F-N/2)*L+N*M/2)+F*N*(4*Z+r+M*M/2-M*lt)
                         +F*(2*F-N)*(o+L*L/2-L*lt))+F*(N-F))
            kq=quark(x,L,M,o,r)+quark(1-x,M,L,r,o)
            return ((kg+kp) if g else kq/2)*tree
        return mp.matrix(colors(c))
    return list(sum((term(*z) for z in [(t[0],t[1],t[2],True),(t[1],t[2],t[0],False),(t[2],t[1],t[0],False)]),mp.matrix(6,1)))
def coll_events(t,x,r):
    # labels 0,1 = pair P, 2,3 = hard legs. z-dependence of their lab energies is free.
    h,a,b=t
    y=1-x
    for i in range(4):
        q=2*mp.sqrt(r*h*x*y*b/a)*mp.cos(mp.pi*i/2+mp.mpf('.314'))
        ev=[r,a*x,b*x+r*y*h/a+q,a*y,b*y+r*x*h/a-q,h]
        yield [v/sum(ev) for v in ev]
def soft_ev(t,r):
    h,a,b=t
    ev=[h,a,r*mp.mpf('.47'),b,r*mp.mpf('.27'),r*mp.mpf('.57')]
    return [v/sum(ev)for v in ev]
def err(A,B):
    return [float((x-y)/(1+abs(y)))for x,y in zip(A,B)]
def checks():
    mp.dps=48
    t=samples()
    rows=[]
    for j in (2,3,4,5,6,7,8,9):
        r=mp.mpf(10)**(-j)
        eve=soft_ev(t,r)
        observed=[r*r*y for y in run([eve])[0]]
        expected=[r*r*y for y in soft(eve)]
        delta=err(observed,expected)
        print(j,'S',*['%.3g'%d for d in delta],flush=True)
        rows.append(dict(test='S',scale=j,delta=delta))
        for x in map(mp.mpf,['.31','.68']):
            e=list(coll_events(t,x,r));y=run(e)
            observed=[r*sum(s)/4 for s in zip(*y)]
            expected=col(t,x,r)
            delta=err(observed,expected)
            print(j,'C',float(x),*['%.3g'%d for d in delta],flush=True)
            rows.append(dict(test='C',x=float(x),scale=j,delta=delta))
    return rows
if __name__=='__main__':
    data=checks()
    (root/'results/v20virt_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf-8')


