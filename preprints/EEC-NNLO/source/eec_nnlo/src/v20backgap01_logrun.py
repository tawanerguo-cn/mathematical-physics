"""Assemble the l^0 mirror logarithm with an explicit endpoint check."""
from v20backgap01_logsolve import *
from v20backrad_two import B0
def poch0(k,u):
    x=s.Symbol('x')
    return s.prod(i+u*x for i in range(1,k))if k>0 else 1/s.prod(i+u*x for i in range(k,1))
@cache
def gbubble(z,m,i,j):
    x=s.Symbol('x')
    num=((1+z,1),(2+m,2-2*S),(-z-m-2,-2+2*S),
         (1-i,1-S),(1-j,1-S),(i+j-1,2*S-1))
    den=((-z,0),(-1-m,-1+2*S),(3+z+m,3-2*S),
         (i,S),(j,S),(2-i-j,2-2*S))
    g=reg(gg(tuple(a for k,a in num),tuple(a for k,a in den)))
    q=s.cancel(s.prod(poch0(k,a)for k,a in num)/s.prod(poch0(k,a)for k,a in den))
    a=s.series(q.subs(S,0),x,0,2).removeO()
    c=s.series(s.cancel(s.diff(q,S).subs(S,0)),x,0,2).removeO()
    expr=s.expand((a*sum(s.diff(w,S).subs(S,0)*x**n for n,w in enumerate(g[:4]))+
                   c*sum(w.subs(S,0)*x**n for n,w in enumerate(g[:4])))/(4*x))
    return sum(expr.coeff(x,j)*x**j for j in range(-4,1))
def free():
    x=s.Symbol('x')
    out=defaultdict(lambda:s.S.Zero)
    for k in (3,2):
        tab=logtable(k)['G']
        for (col,z,m,i,j,n,r,p),v in tab.items():
            a=B0(r,-r-p)[1]
            if not a:continue
            v0=sum(q*x**n for n,q in v.series(6).items())
            out[k,col]+=v0*gbubble(z,m,i,j)*s.Rational(str(a))
    return {(k,col,l):s.expand(v).coeff(x,l)for (k,col),v in out.items()for l in range(-5,1)}
def render(z,cap):
    return {k:{color:{n:str(s.expand(z.get((k,c,n),0)))for n in range(-5,cap-5)}for c,color in enumerate(colors)}for k in (2,3)}
def run(cap=6,e=5,d=1):
    X=defaultdict(lambda:s.S.Zero)
    out={}
    for tag in 'AC':
        Q0=getw(tag,cap)
        for u,v in product((d,-d),(e,-e)):
            R0=LogEngine(tag,u,v).run(Q0,cap)
            out[f'{tag}_{u}_{v}']=render(R0,cap)
            for key,x in R0.items():X[key]+=x/4
            (results/'v20backgap01_logparts.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    G=free()
    out['G']=render(G,cap)
    for key,x in G.items():X[key]+=x
    (results/'v20backgap01_logparts.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    M=render(X,cap)
    (results/'v20backgap01_log.json').write_text(json.dumps(M,indent=2)+'\n',encoding='utf8')
    print(json.dumps(M),flush=True)
    return M
if __name__=='__main__':
    install(865)
    run(*map(int,sys.argv[1:]))
