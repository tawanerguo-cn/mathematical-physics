"""Optional general-z evaluation of the last Euler functional."""
from v20rb9_fast import outer_fast as half_fast, stage, second, beta_poly
from v20rv_fuchs import C,Mat,half,B
from flint import arb as R
from collections import defaultdict

def outer_fast(base,G,offset,h,N,angles=('0.5',),shift=None,reg=0):
    # Keep the production half-angle and moment implementation unchanged.
    direct=[z for z in angles if z=='M1'or (z not in ('M0','C_parameter') and float(z)==.5)]
    other=[z for z in angles if z not in direct]
    out=half_fast(base,G,offset,h,N,direct,shift,reg)if direct else defaultdict(dict)
    if not other:return out
    fixed=[z for z in other if z not in ('M0','C_parameter')]
    if not all(0<float(z)<1 for z in fixed):raise ValueError('Open angles are required')
    keys,U,P=stage(base,G,offset,h,N,reg)
    eta=2*h+1
    L=4*h-2
    pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*eta.gamma()
          /(2*h*h.gamma()*(4*h-1).gamma()))
    delta=half**(4*N//5)if shift is None else C(shift)
    if 'M0'in other:
        # In the last convolution, L-(alpha+beta)=1. The remaining
        # beta average of t=x+(1-x)u is (h+(4h-1)x)/(5h-1).
        Q=defaultdict(lambda:0*next(iter(P.values())))
        for k,v in P.items():
            Q[k]+=h*v
            Q[k+1]+=(4*h-1)*v
        row=beta_poly(U,3*h-3+delta,5*h-1+delta,N,Q)
        norm=pref*B(h,4*h-1)/(5*h-1)
        for j,k in enumerate(keys):out[k]['M0']=norm*row[j,0]
    if not fixed and 'C_parameter'not in other:return out
    F,Y=second(U,L+delta,4*h-1,{(k,0,0):v for k,v in P.items()},N)
    if 'C_parameter'in other:
        Z={k:v for (k,r,s),v in Y.items()}
        q=min(Z)
        row=beta_poly(F,3*h-2+q,h+1,N,{k-q:v for k,v in Z.items()})
        for j,k in enumerate(keys):out[k]['C_parameter']=6*pref*row[j,0]
    for z,column in F.values(fixed,N,vector=True).items():
        x=C(z)
        row=sum((v*column*x**k for (k,r,s),v in Y.items()),Mat(len(keys),1))
        norm=pref*x**(2*h-3)*(x*(1-x))**(h-1)
        for j,k in enumerate(keys):out[k][z]=norm*row[j,0]
    return out

if __name__=='__main__':
    from v20rb7_cross import inputs,cross_table,projection,ctx
    from v20rb7_solve import outer
    ctx.prec=510
    h=C('1.043').mid()
    tab=cross_table(inputs((341,)))
    F,G,offset=projection(h,tab,146)
    from v20master_rr import collect,evaluate
    rr=evaluate(collect(inputs((341,))),h-1,150)
    angles=['.3','.5','.68','M0','C_parameter']
    z=outer_fast(F,G,offset,h,184,angles,'1e-15','2e-15')
    ref=outer(F,G,offset,h,184,angles,'1e-15')
    for k,row in z.items():
        for a,v in row.items():
            ratio=v/ref[k][a]-1
            print(k,a,v.str(14),ratio.str(6))
            if a=='M0':
                print('inclusive', (v/rr[k][0]-1).str(6))
                assert abs(v/rr[k][0]-1)<1e-11
            assert abs(ratio)<(1e-12 if a in ('M0','C_parameter') else 1e-18)



