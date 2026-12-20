"""Complete Fff as independent proof of concept for the global diagonal expansion."""
from v20rglobal import *
from v20ffcol import majorant,_terms
from v20hardff import enclose as hard_enclose

def toq(t):return Q(int(t.p),int(t.q))
def inner_ff(u,M):
    # Bound |z C_j - Taylor_M| for |z|<=u.
    return tuple(u**(M+1)/(1-u)*(element(A)+element(B)*(M+1+u/(1-u)))
                 for A,B in majorant())

def outer_ff(r,d):
    """Sup norm of theta(w)*Fff(theta(w)) on the w circle. No triangle series used."""
    # In the small-z region exploit cancellation of all spurious rational poles.
    L=log_bound(d,r)
    small=inner_ff(arb(1)/2,0)
    leading=list(map(element,rows_exact('Fff',0)[0]))
    B0=sum((abs(a)+v)*L**j for j,(a,v)in enumerate(zip(leading,small)))
    # For t=(1+w)/(sqrt(d-1)*(1-w)), |t|^2/Re t <= M.
    M=(1+r)/(arb(d-1).sqrt()*(1-r))
    M=M.max(arb(2))
    Z=M/2
    D=1+M*(2+M)
    # Along all scaled rays: |1/(1-u z)| <= D for 0<=u<=1.
    P=Z*D
    bounds={'1':arb(1),'lt':P,'lt**2':P**2,'lt**3':P**3,
        'L2z':P,'L3z':P,'L2z*lt':P*P,'S':P*P,'R':2*P*P,
        'u':D,'g':2*D,'odd3':2*D+4*Z*D**2,'L2zu':9*Z*D**2}
    B=arb(0)
    for family,w,j,k,l,poly,pole in _terms():
        g=M**len(w) if isinstance(w,tuple) else bounds[w]
        s=sum(arb(abs(a))*(2**(-n) if n<0 else Z**n) for n,a in poly)
        s+=arb(abs(pole))*(1+M**2)
        B+=Z*s*g*L**j*2**(k+l)
    return B0.max(B).abs_upper()

def demo(d=12,m=320,J=320,digits=45):
    from v20ffcol import coefficients
    if m<=321:sources=rows_exact('Fff',m)
    else:
        e=coefficients(m-1)
        sources=[e[i-1]for i in range(m+1)]
        assert all(tuple(map(sp.sympify,v))==sources[i]for i,v in enumerate(rows_exact('Fff',321)))
    print('input rows',len(sources),flush=True)
    with ctx.workdps(max(ctx.dps,90+max(m,J)//2)):
        poly=composed(sources,d,J)
        print('polynomial radii',max(v.rad()for v in poly).str(7),flush=True)
        r=arb(1)-arb(10)/(J+1)
        A=outer_ff(r,d)
        rho=arb(4)/17
        assert z_bound(d,rho)<rho
        u=z_bound(d,rho)
        H=at(log_bound(d,rho),inner_ff(u,m))
        results=[]
        for s in ('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99'):
            arg=arb(s);w=angle(arg,d);q=abs(w)/rho
            v=at(w,poly)/arg
            a=(H*(1-q**(J+1))/(1-q)/arg).abs_upper()
            target=hard_enclose(s,digits)
            if not abs(w)<r:continue
            t=abs(w)/r
            b=(A*t**(J+1)/(1-t)/arg).abs_upper()
            z=v+arb(0,a+b)
            assert z.overlaps(target),(s,z,target)
            rec=dict(z=s,partial_sum=v.str(46),inner=a.str(8),outer=b.str(8),
                     enclosure=z.str(50),reference=target.str(47),absolute_gap=abs(v-target).str(5))
            results.append(rec)
            print(s,a.str(3),b.str(3),rec['absolute_gap'],flush=True)
        return dict(scope='Fff only, Born dz. Full square angular polynomial from finite collinear rows. Reference via GPL.',
                    depth=m,angular_degree=J,d=d,rho='4/17',radius=r.str(24),norm=A.str(16),points=results)
if __name__=='__main__':
    import sys
    n=int(sys.argv[1]) if len(sys.argv)>1 else 320
    a=demo(m=n,J=n,digits=max(50,n//14))
    name='v20rglobal_ff'+(''if n==320 else '_'+str(n))+'.json'
    (RES/name).write_text(json.dumps(a,indent=1)+'\n',encoding='utf8')
