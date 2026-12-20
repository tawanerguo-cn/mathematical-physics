"""Project the complete mixed/same-secondary spin sums before numerical evaluation."""
from v20ab_regbasis import *
a=A+u;b=B+u
H=1-b
D=(a+b)**2-4*u
def spin(ps=True):
    def comp(x,y):return [4*u*x[0],x[1]*y[1],(x[1]*y[2]+x[2]*y[1])/2,x[2]*y[2]]
    g=A*B-2*u*S
    if ps=='iso':return [12*u,A*A,g,B*B]
    if ps=='aa':return comp((A*A,A*A,g),(A*A,A*A,g))
    if ps=='ab':return comp((g,A*A,g),(g,g,B*B))
    if ps=='bb':return comp((B*B,g,B*B),(B*B,g,B*B))
    if not ps:
        p=2*u/D
        d1=A*(a+b)-2*u*H;d2=B*(a+b)-2*u*(1-a)
        return [F.make(1),(p*A*A+(1-3*p)*d1*d1/D)/(4*u),
                (p*(A*B-2*u*S)+(1-3*p)*d1*d2/D)/(4*u),
                (p*B*B+(1-3*p)*d2*d2/D)/(4*u)]
    K=H*(a+b)/2;J=S*G
    N2=(K-A)**2+H**2*u
    m2=N2*N2*(K*K+J/2)
    m3=u*H*N2*K*(K*K+3*J/2)
    m4=u*u*H*H*(K**4+3*K*K*J+3*J*J/8)
    k=2-H
    return [m2,(H*H*m4-2*H*A*m3+A*A*m2)/(4*u),
            (H*k*m4-(H*(B+2*u)+k*A)*m3+A*(B+2*u)*m2)/(4*u),
            (k*k*m4-2*k*(B+2*u)*m3+(B+2*u)**2*m2)/(4*u)]
def proj(kind,ps=True,skip=False):
    h=spin(ps)
    rows0=rows(kind,True,True)
    out={}
    for name in sorted(rows0[0]):
        if skip and name=='const':continue
        out[name]=sum(c.get(name,F())*k for c,k in zip(rows0,h))
        print(kind,ps,name,len(out[name].n),flush=True)
    return out
if __name__=='__main__':
    import sys
    for src in sys.argv[1:]:
        kind=src[0]
        out=proj(kind,(src!='qs') if len(src)<=2 else src[1:],False)
        inspect([out],False)
        data={k:[pdata(p.n),pdata(p.d)] for k,p in out.items()}
        (ROOT/f'build/v20ab_proj_{src}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
