"""Exchange the final Euler integration with z for M2. Independent C check for ids 30/170."""
from mpmath import mp
from v20rrsum import D,localcontext,get,save,fmt
from v20rrsum_eval import circle,delta
from v20rb7_cross import inputs,cross_table,projection
from v20rb9_fast import beta_poly,stage
from v20rv_fuchs import C,Mat,B,Sys,blocks,eye,stack,half,ctx
from flint import arb as R

def prepare():
    T=[(i,e,[r for r in rows if r[0]==4])for i,e,rows in inputs((30,170))]
    ctx.prec=720
    tab=cross_table(T)
    def calc(h,N,angles,shift,reg):
        base,G,offset=projection(h,tab,N)
        keys,U,P=stage(base,G,offset,h,N,reg)
        assert min(P)>=0
        d=4*h-1; c=d+h
        # V=(H(1-x) U, U), H(t) = 2F1(1,d;c;t).
        I=eye(U.A.nrows())
        H=half.hypgeom_2f1(1,d,c)
        V=Sys(blocks(U.A+I*(h-1),I*(1-c),0*I,U.A),
              blocks(U.B+I*(1-c),I*(c-1),0*I,U.B),stack(U.v*H,U.v))
        Q={n:Mat([r+[C(0)]*I.nrows()for r in m.tolist()])for n,m in P.items()}
        eps=C(shift)*3
        M1=beta_poly(U,3*h-2+eps,c+eps,N+36,P)
        M2=beta_poly(V,3*h-1+eps,c+eps,N+36,Q)
        pref=((-3*R.const_euler()*(h-1)).exp()*B(h,h)*(2*h+1).gamma()
            /(2*h*h.gamma()*(4*h-1).gamma()))*B(d,h)
        return {k:{'M1':pref*M1[j,0],'M2':pref*M2[j,0]}for j,k in enumerate(keys)}
    return calc,{30:{'FAf'},170:{'FAf'}},720

def run():
    solver=prepare()
    settings=[(10,'.005',185),(14,'.003',220)]
    low,high=[circle(solver,['M1','M2'],cfg,j,True)for j,cfg in enumerate(settings)]
    ref=get('v20master_rr')['results']['other34']['groups']
    direct=get('v20rrsum_eval_rb7_cross')['by_id']
    rows={}
    for idx,t in high.items():
        m=ref[idx]['values']['FAf']['M1']
        C0=direct[idx]['C_parameter']['FAf']
        C1=[6*(D(x)-D(y))for x,y in zip(m,t['M2']['FAf'])]
        def comp(a,b):
            return max(abs(D(x)-D(y))/(1+abs(D(y)))for x,y in zip(a,b,strict=True))
        shifts=dict(two_circles=max(delta(t[z],low[idx][z])for z in t),
                    M1=comp(t['M1']['FAf'],m),C_parameter=comp(C1,C0))
        sign=1 if idx=='30'else -1
        m1_open=D(sign)/108
        with mp.workdps(74):
            pi2=D(str(mp.pi**2))
        c_open=D(sign)*(pi2/18-D(19)/36)
        print(idx,shifts,'M1',m[3],'M2',t['M2']['FAf'][3],'C',C1[3],'open',c_open,flush=True)
        assert max(shifts.values())<D('1e-10')
        assert abs(D(m[3])-D(sign)/72)<D('1e-15')
        assert abs(D(t['M2']['FAf'][3])-D(sign)*(D(7)/72-pi2/108))<D('1e-15')
        assert abs(C1[3]-c_open-D(sign)/36)<D('1e-15')
        rows[idx]=dict(M1=m,M2=t['M2']['FAf'],C_parameter=list(map(fmt,C1)),
            b_minus3_open_M1=fmt(m1_open),b_minus3_open_C=fmt(c_open),
            scaled_shifts={k:fmt(v)for k,v in shifts.items()})
    save('_moments',dict(scope='FAf only. M1 from independent inclusive archive, M2 from exchanged Euler integrals, b=-epsilon.',
        settings=settings,powers=list(range(-6,1)),rows=rows))

if __name__=='__main__':
    with localcontext()as dc:
        dc.prec=64
        run()

