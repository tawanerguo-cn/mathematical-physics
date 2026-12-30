"""Match nested callback residues label by label, before integrating."""
from v15a_match import inspect,A,W,SD,s,combine,ROOT,make,mp,np,json
from v5ad_limits import functions

# j, I G K L, type, zero-based callback groups (real event #0).
table=[
 (3,1542,'D',[[4],[20,71],[33,74],[34,73],[35,79],[36,80],[39,85],[40,86]]),
 (3,2541,'D',[[3],[29,62],[32,75],[31,76],[37,77],[38,78],[43,81],[44,82]]),
 (5,1342,'D',[[1],[16,68],[31,76],[32,75],[36,80],[35,79],[41,87],[42,88]]),
 (5,2341,'D',[[6],[26,58],[34,73],[33,74],[38,78],[37,77],[45,83],[46,84]]),
 (3,1524,'X',[[10,52],[41,87],[42,88],[45,83],[46,84],[47,89],[48,90]]),
 (5,1324,'X',[[9,51],[39,85],[40,86],[43,81],[44,82],[48,90],[47,89]]),
 (3,1524,'Y',[[5,6],[9],[19],[28],[29],[30]]),
 (4,1523,'Y',[[5,6],[9],[23],[31],[32],[33]])]
def chart(p,j,igkl,kind):
    I,G,K,L=p[[int(z)-1 for z in str(igkl)]]
    J=p[j-1]
    m,n=combine(I,G,K)
    def E(a,b):return 2*s(a,b)/(s(a,J)*s(J,b))
    M,N,R=E(m,L),E(n,L),E(m,n)
    U,V,T=E(I,L),E(K,L),E(I,K)
    b=R-T-M-N+U+V
    H=A(I,G,K)*A(m,L,n)*W([m,n,L])
    if kind=='D':
        H=-SD(I,G,K)*A(m,n,L)*W([m,n,L])/32
        row=[2*N,-2*R,-N,-V,T+b,R,-U,M]
    if kind=='X':
        H/=32
        row=[-2*R,M,-U,N,-V,R,T+b]
    if kind=='Y':
        H/=16
        row=[M+N,-R/3,-2*R/3,-U,-V,T+b]
    return H*np.asarray(row),H*b

def symbolic():
    import sympy as sy
    body=functions('core/ants.f','A40')
    lines=[]
    for line in body.splitlines():
        if line[:1] in ('c','C','*') or not line.strip():continue
        if line[5:6].strip():lines[-1]+=line[6:72]
        else:lines.append(line[6:72])
    out=[]
    a,b,c,u,v,w,t=sy.symbols('a b c u v w t')
    for leg,vals,eik in [(3,[a,u*t,b,v*t,c,w*t],2*b/u/w),(4,[a,b,u*t,c,v*t,w*t],2*c/v/w)]:
        d=dict(zip('s12 s13 s14 s23 s24 s34'.split(),vals))
        for line in lines:
            if '=' not in line:continue
            name,expr=line.replace(' ','').replace('0d0','0').split('=')
            if name in ('s134','s234','s1234','wt','A40'):d[name]=eval(expr,{'__builtins__':{}},d)
        # A40 on the normalized four-body momentum sum.
        val=sy.cancel((t**3*d['A40']).diff(t).subs(t,0))
        assert sy.cancel((t**3*d['A40']).subs(t,0))==0
        diff=sy.cancel((val-eik*(b/c+c/b+2*a/(b*c))).subs(a,1-b-c))
        print(leg,diff)
        assert diff==0
        out.append(str(diff))
    return out
def run():
    from itertools import permutations
    mp.dps=48
    out=[]
    for power in (3,5,7,9):
        h=mp.mpf(10)**(-power)
        rows=np.zeros((8,2))
        for j in (3,4,5):
            p0=make(5,[],[j],h)
            P=np.array([[str(x) for x in (*v,e)]for v,e in p0],dtype=np.longdouble)
            legs=[k for k in range(5) if k!=j-1]
            for order in permutations(legs):
                p=P.copy();p[legs]=P[list(order)]
                _,_,ts,_=inspect(5,10,p=p)
                for i,(jj,igkl,kind,groups) in enumerate(table):
                    if j!=jj:continue
                    want,b=chart(p,j,igkl,kind)
                    vals=[ts[0,int(kind=='Y'),ids].sum() for ids in groups]
                    err=abs(vals-want)/(10**(2*power)+abs(want))
                    if err.max()>1e-4 and power>=7:print(j,i,want*1e-14,np.asarray(vals)*1e-14);raise ValueError
                    rows[i]=np.maximum(rows[i],[err.max(),abs(sum(vals))/(10**(2*power)+abs(b))])
        out.append(dict(power=power,errors=rows.tolist()))
        print(power,rows.max(0))
    return out
if __name__=='__main__':
    obj=dict(table=table,hard_permutations=24,data=run(),symbolic_A40=symbolic())
    (ROOT/'results/v17a_match.json').write_text(json.dumps(obj,indent=1)+'\n')
