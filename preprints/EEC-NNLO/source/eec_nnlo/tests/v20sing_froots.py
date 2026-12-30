"""Exact root count for the second angular integral in the 12 and 34 F orbits."""
from v20sing_fphi import ROOT,s4v3,json
from flint import fmpq_mpoly_ctx

def check():
    ring=fmpq_mpoly_ctx.get(('h','x','y','v'))
    h,x,y,v=ring.gens();s=x+y;e=1-s+v
    D=s**2-4*v;A=x-v;B=y-v
    M=A*(A+B)-2*v*e
    N=A*D-(s-2*h)*M
    rr=(D-(s-2*h)**2)*(A*A*D-M*M)
    U=2*D
    labels={'a':N,'b':U*A-N,'c':U*(h-v)-N,'d':U*(y-h)+N,
            'h14':U*(v-x*h)+N,'h23':U*(y*(1-s+h)-h+v)+N}
    out={}
    for k,F in labels.items():
        P=(F**2-rr)//(4*D)
        assert P*4*D==F**2-rr
        t,f=P.factor()
        assert t==1 and all(int(n)%2==0 for p,n in f)
        Q=ring.constant(1)
        for p,n in f:Q*=p**(int(n)//2)
        assert Q**2==P
        out[k]=str(Q)
    assert all(s.split(':')[0] in ('l0','l1','lsm1','lsm1_2mh','lsm1_2mht','i3m','mX','mY','mZ')for s,d,N in s4v3.blocks())
    # The only phi-dependent dilog is Li2(1-s23/t4) or Li2(1-s23/t1).
    ls=[s for s,d,N in s4v3.blocks()if s.startswith('lsm1:')]
    assert set(ls)=={'lsm1:s12,t4,s23,t4','lsm1:s34,t1,s23,t1'}
    extra={}
    for k,F in {'12_t4':U*h-labels['c'],'12_t1':U*(1-x)-labels['c'],
                '34_t4':U*(1-y)-labels['b'],'34_t1':U*(s-h)-labels['b']}.items():
        p=(F**2-rr)//(4*D)
        assert 4*D*p==F**2-rr and p.degrees()[0]<=2
        extra[k]=str(p)
    return {'square_norms_times_D':out,'quadratic_norms_times_D':extra,'lsm1':ls}
if __name__=='__main__':
    row=check()
    print(row['square_norms_times_D'])
    (ROOT/'results/v20sing_froots.json').write_text(json.dumps(row,indent=1)+chr(10),encoding='utf-8')
