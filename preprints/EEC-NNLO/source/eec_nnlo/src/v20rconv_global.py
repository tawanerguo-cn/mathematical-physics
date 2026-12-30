"""Whole-cut certificates from compressed ray audits and raw source counts.
These deliberate overestimates do not contract any high-order moment.
"""
import gzip,json
from math import factorial,prod,ceil
from fractions import Fraction
from collections import Counter
from v20cones import geometries
from v20input import getlines,results,files
from flint import arb,ctx
from v20rconv_resum import tail,chart

def rv_table():
    use=Counter((s,i)for e,m,L in getlines('RV') for s,i,*_ in L)
    Y=h=d=0
    decoder=json.JSONDecoder()
    for tag,f in files.items():
        # Parse one Feynman graph at a time.
        source=gzip.decompress((results/f).read_bytes()).decode('utf8')
        start=source.index('[',source.index('"rows"'))
        i=start+1;index=0
        while True:
            while source[i] in ' \r\n\t,':i+=1
            if source[i]==']':break
            item,i=decoder.raw_decode(source,i)
            w=use.pop((tag,index),0);index+=1
            if not w:continue
            t=0
            for entry in item[-1]:
                p,q,a,*row=entry
                if len(row)==1:row=row[0]
                assert len(row)==11 and q and min(row)>=0
                h=max(h,2*row[6]+sum(row[7:]))
                d=max(d,a);t+=abs(p)
            Y+=w*t
        meta=json.loads(source[:start]+'[]'+source[i+1:])
        p,q=meta.get('multiplier',[1,1]);assert q
        # All multipliers in the current input have absolute value <=1.
        assert abs(p)<=abs(q),(tag,p,q)
    assert not use
    return Y,h,d

def inputs(cut):
    # Bound the coefficient one-norm after replacing D by 4+2b.
    if cut=='RV':
        W,r,d=rv_table()
        u=max(len(M) for e,M,L in getlines(cut))
        m=max(len(e)+len(M)-3 for e,M,L in getlines(cut))
        a=(r+3)**2+6*r*r
        W*=6**d*(1+r//2)*a**(r//2)*(3*u)**r
    else:
        W=r=d=u=m=0
        for e,L in getlines(cut):
            for c,j,h,p,q in L:
                assert q
                W+=abs(p)
            m=max(m,len(e)-(2 if cut=='RR' else 1))
    ext=max(len(e)for e,*_ in getlines(cut))
    g=1+3*(1+ext+u*(u-1)//2)
    source=12*g**5+72*g**4
    # At most (2m)^m ways of splitting m labelled source derivatives.
    W*=max(1,2*m)**m*factorial(m)*(5+m)**m
    return W,r,u,m,source

def stats(kind,cut):
    name=kind+'_'+cut
    read=lambda f:json.loads((results/f).read_text(encoding='utf8'))
    d=read('v20degrees_'+name+'.json')
    c=read('v20cones_'+name+'.json')
    data=json.loads(gzip.decompress((results/('v20degrees_'+name+'.json.gz')).read_bytes()))
    v=W=A=M=sl=0
    for i,((e,m,V),(L,S))in enumerate(zip(geometries(kind,cut),data,strict=True)):
        assert len(V)==len(L)==len(S)
        n=len(V[0])
        v=int(max(v,max(abs(y)for row in V for y in row)))
        A=max(A,sum(sorted([max(0,1-a)for a in L],reverse=True)[:n]))
        M=max(M,max(0,1-min(L)))
        if kind=='mellin':
            col=1+int(cut=='RR')
            w=[max(0,row[col])for row in V]
            S=[s+h for s,h in zip(S,w)]
            assert max(w)<=2
            assert all(a>=0 and (s>0 or a>0) for a,s,h in zip(L,S,w)if h)
            W=int(max(W,sum(sorted(w,reverse=True)[:n])))
        sl=max(sl,max(abs(s)for s in S))
    return dict(dim=c['max_dimension'],cones=c['simplices'],entries=v,
                max_slope=sl,
                mass=d['twice_largest_mass'],ratio=ceil(Fraction(c['worst_M_over_constant'])),
                shifts=A,max_shift=M,max_weight=W)

def whole(cut):
    W,r,u,m,S=inputs(cut)
    out={}
    for kind in ('point','mellin'):
        f=stats(kind,cut)
        n,M,A,V=f['dim'],f['max_shift'],f['shifts'],f['entries']
        L=2 if kind=='mellin' else 1
        b=4*L*max(4,f['max_slope'])  # beta=1/b
        D=24*V*n
        q=4*D*f['ratio']
        Hmax=10+m+(4+u+r if u else 0)
        neg=3+max(0,u-4)
        # Uniform axis regularization. All but one shifted factor >= 1/2.
        shift=(2**(M+1)*factorial(M)*(M+1)*b)**n
        common=32*W*factorial(n)*V**n*f['cones']*shift
        common*=b**int(cut=='UV')
        common*=(2*S)**m*2**Hmax*f['mass']**neg
        f.update(beta_inverse=b,total_degree_bound=D,unit_radius_inverse=q)
        if kind=='point':
            C=common*2**(2*(m+A))*64*q**A
            f.update(H=2*(3+m+A)+1,C_exponent2=C.bit_length(),tau_power=5+m+A)
        else:
            # Additional phase and neighbourhood inflation of denominators.
            C=common*8*2**neg*q**A
            f.update(C_exponent2=C.bit_length(),rho_inverse=q**f['max_weight'])
        out[kind]=f
    out.update(max_edge_derivatives=m,max_loop_rank=r,max_loop_size=u,source_mass=S)
    return out

def whole_tail(a,r0,r,N):
    f=a['point']
    u=arb(r0)
    tau=(u/(1+u)).min(1/(1+u))
    return tail(arb(2)**f['C_exponent2']*tau**(-f['tau_power']),f['H'],chart(r,r0),N)

def whole_local(a,r0,d,N,angle=True):
    """Bound E or f after groups n<=N (lambda=n/2+O(b)), on the ring |omega|=d."""
    p=a['mellin']
    D,W,q=p['dim'],p['max_weight'],p['unit_radius_inverse']
    c,t=arb(r0),arb(d)
    if not (N>=0 and c>0 and 0<t<1):raise ValueError((N,r0,d))
    u=((1+t)/(1-t))**2
    lo,hi=c/u,c*u
    v=(hi*p['rho_inverse']).sqrt()
    n=N+1
    ratio=v*((arb(n+2)/(n+1))**(2*D))
    if not ratio<1:return arb('+inf')
    out=arb(2)**p['C_exponent2']*(18*8**3)**D
    out*=arb(q)**(D+arb(W)/4)*hi**(-arb(1)/4)*(n+1)**(2*D)*v**n/(1-ratio)
    out*=(arb.pi()/4).exp()
    if angle:
        beta=arb(1)/p['beta_inverse']
        out*=4*(1+hi)**3/(lo**(3+beta)*(2*N+1))*(arb.pi()*beta).exp()
    return out

def run():
    ctx.prec=160
    data={}
    for cut in ('UV','RR','RV'):
        a=whole(cut)
        R=1;T=4
        N=32
        while not whole_tail(a,R,T,N)<arb('1e-30'):N+=32
        a['example']=dict(r0=R,r=T,N=N,outer=str(whole_tail(a,R,T,N)))
        rho_inv=a['mellin']['rho_inverse']
        c=arb(1)/(8*rho_inv)
        n=32
        while not whole_local(a,c,arb(1)/3,n)<arb('1e-30'):n+=32
        a['local_example']=dict(r0='1/'+str(8*rho_inv),d='1/3',N=n,
                                ring=str(whole_local(a,c,arb(1)/3,n)))
        data[cut]=a
        print(cut,a,flush=True)
    (results/'v20rconv_global.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()

