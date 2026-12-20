"""Regroup projected scalar integrals in Taylor remainders at zero spatial momentum."""
from v20ab_proj import *
def load(src):
    def o(data):return C.from_dict({tuple(map(int,c[:-2])):fmpq(*c[-2:]) for c in data})
    path=ROOT/f'build/v20ab_proj_{src}.json'
    if not path.exists():
        out=proj(src[0],(src!='qs') if len(src)<=2 else src[1:],False)
        path.parent.mkdir(exist_ok=True,parents=True)
        path.write_text(json.dumps({k:[pdata(p.n),pdata(p.d)] for k,p in out.items()},separators=(',',':'))+'\n',encoding='utf-8')
        return out
    d=json.loads(path.read_text(encoding='utf-8'))
    return {k:F(o(n),o(v)) for k,(n,v) in d.items()}
def stabilize(src,p):
    q=src!='gp'
    l=x if q else 1-x
    c=B+l*A
    h=1-l
    mu=u+c/2
    me=mu+h*(A+S/2)
    dD=u*(u+c+l*S)
    dE=u+h*A
    for key,M,d,n in [('S4',me,dE,2 if q else 0),('S6',mu,dD,3 if q else 2)]:
        if not n:continue
        R=M*M-d
        q0=p[key]
        v=sum(R**i/M**(2*i+1)/(2*i+1) for i in range(n))
        p[key]=q0*R**n
        p['const']+=q0*v
    return p
if __name__=='__main__':
    import sys
    for src in sys.argv[1:]:
        st=time.time()
        p=load(src)
        out=stabilize(src,p)
        inspect([out],True)
        print(time.time()-st,flush=True)
