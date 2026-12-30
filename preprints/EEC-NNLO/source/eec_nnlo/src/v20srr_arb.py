"""The recoil primitive at algebraic directions without factoring a polynomial over a number field."""
from flint import arb,arb_poly as P,ctx,fmpq as Q
from math import prod,isqrt
from itertools import combinations
from collections import defaultdict
from functools import cache
from v20sing_radial import RAW,permute
from v20srr_moment import qangle,CHANNELS
from singlet_eik_wick import ip
from singlet_born import numerator
from v20srr import ROOT
import time,json

@cache
def wickplan():
    # Collect identical dot products and terms once, before numerical substitution.
    keys={};rows=[]
    for sign,m,sig,den in RAW['diagrams']:
        table=defaultdict(int)
        for c,pairs in RAW['kernels'][','.join(map(str,sig))]:
            pattern=[]
            for i,j in pairs:
                coeff=ip(m[i],m[j])
                if not any(coeff):break
                pattern.append(keys.setdefault(coeff,len(keys)))
            else:table[tuple(sorted(pattern))]+=c*sign
        rows.append((tuple((v,p)for p,v in table.items()if v),tuple(den)))
    return list(keys),rows
def real(s):
    keys,rows=wickplan()
    vals=[sum((p*d for p,d in zip(s,k)if d),P([]))for k in keys]
    for terms,den in rows:
        value=sum((c*prod(vals[i]for i in ex)for c,ex in terms),P([]))
        yield value*arb('0.125'),den
def counter(s,k):
    i,j,m,n=k
    a,b,c,d,e,f=s
    # The minus sign of the local subtraction multiplies soft=-4*(...).
    soft=4*(b*j*n-c*j*m-d*i*n+e*i*m)
    for sign,B,C,D,E,x,y in ((1,b,c,d,e,13,7),(-1,d,e,b,c,14,7),(-1,c,b,e,d,13,11),(1,e,d,c,b,14,11)):
        yield sign*soft*numerator(a,B,C,D,E,f),(3,12,x,y,17,18,20,24)
def mask_poly(s,m):
    return sum((x for x,(i,j)in zip(s,combinations(range(5),2))if m>>i&1 and m>>j&1),P([]))
def primitive(s,rows,order,d):
    # A, B and K refer to positions before the flavor permutation.
    rows=tuple(rows)
    masks=sorted(set(m for _,den in rows for m in den))
    factors={i:mask_poly(s,i)for i in masks}
    N=sum((p*prod(factors[i]for i in masks if i not in den)for p,den in rows),P([]))
    F=P([1,1])*P([1,d])
    den=F*prod(factors.values())
    assert den[0]==0 and den[1]==0
    D=den.right_shift(2)
    n1=nd=1
    roots=[]
    for i in masks:
        s0=sum(1<<order[j]for j in range(5)if i>>j&1)
        q=factors[i]
        # The F factor is (1+r)(1+d r). Count shared roots algebraically,
        # never by clustering floating point roots.
        if s0&3==0:n1+=1;nd+=1
        elif s0&3==1:
            n1+=1
            if s0.bit_count()>2:roots.append((-q[0]/q[2],1))
        elif s0&3==2:
            nd+=1
            if s0.bit_count()>2:roots.append((-d*q[0]/q[2],1))
        elif s0!=3:
            disc=q[1]*q[1]-4*q[0]*q[2]
            assert disc>0
            b=q[1]+disc.sqrt()
            roots.extend(((-2*q[0]/b,1),(-b/(2*q[2]),1)))
    roots.extend(((arb(-1),n1),(-1/d,nd)))
    assert sum(i for a,i in roots)==D.degree()
    assert all(a<0 for a,i in roots)
    # At the interior evaluation nodes the only coincident roots are the
    # two counted above. A nongeneric collision must be handled separately.
    if any(a.overlaps(b)for (a,k),(b,h)in combinations(roots,2)):
        raise ArithmeticError('accidental pole collision')
    assert all(N[i].contains(0)for i in range(D.degree()-1,N.degree()+1))
    total=arb(0);rem=arb(0)
    for a,k in roots:
        if k==1:
            r=N(a)/D.derivative()(a)
            rem+=r;total-=r*(-a).log()
            continue
        t=P([a,1]);u,v=N(t),D(t)
        c=[]
        for j in range(k):
            c.append((u[j]-sum(c[i]*v[k+j-i]for i in range(j)))/v[k])
        rem+=c[-1]
        total+=-(-a).log()*c[-1]+sum(c[k-i-1]/((-a)**i*i)for i in range(1,k))
    assert rem.contains(0)
    return total
def total(sh):
    out=[]
    for order,mult in (((0,1,2,3,4),2),((0,2,1,3,4),4),((0,4,2,3,1),4)):
        s=permute(sh['real'],order)
        y=primitive(s,real(s),order,sh['d'])
        if order[1]!=4:
            t=permute(sh['born'],order[:4])
            k=[sh['k'][j]for j in order[:4]]
            a,b,c,d,e,f=t
            v=(a,b,c,k[0],d,e,k[1],f,k[2],k[3])
            y+=primitive(v,counter(t,k),order,sh['d'])
        out.append(y*mult*sh['H']**5*sh['P']*sh['e']/128)
    return out
def cast(shape):
    out={k:arb(shape[k])for k in ('H','P','e','d')}
    for k in ('real','born','k'):out[k]=[P(p)for p in shape[k]]
    return out

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def norm(a):return dot(a,a)
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def times(a,c):return tuple(x*c for x in a)
def minus(a):return times(a,-1)
def ang(a,b):return norm(plus(a,minus(b)))/4
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
def rotor(axes,choice,h,v):
    n=axes[choice]
    w=(1,0,0)if abs(n[2])>arb('0.75')else (0,0,1)
    v1=cross(n,w)
    v1=times(v1,1/norm(v1).sqrt())
    v2=cross(n,v1)
    s,c=(2*v).sin_cos_pi()
    D=h*h+(1-h)**2
    t=plus(times(n,(1-2*h)/D),times(plus(times(v1,c),times(v2,s)),2*h*(1-h)/D))
    assert norm(t).contains(1)
    g=arb(0)
    for a in axes:
        x=(ang(a,t)*ang(a,minus(t))).sqrt()
        g+=1/(2*x*(1+2*x))
    return t,len(axes)/g
def pull(a,k,L):
    u,v=ang(a,k),ang(a,minus(k))
    return times(plus(times(plus(a,times(k,-dot(a,k))),L),times(k,v-L*L*u)),1/(v+L*L*u))
def event(z,N,number,shift=0):
    z=arb(qangle(z));base=(4*N,4*N,2*N,N,5*N,N)
    den=1<<41;prime=(2,3,5,7)
    q=number;nodes=[None]*6
    for j in range(5,-1,-1):
        ind=q%base[j]
        if j>=2:
            alpha=isqrt(prime[j-2]*den**2)%den
            offset=Q(2*((q+1+shift)*alpha%den)+1,2*den)
            nodes[j]=arb((ind%N+offset)/N)
            if j==2:ki=ind//N
            if j==4:ci=ind//N
        else:
            nodes[j]=(arb(ind//2)+(1+(2*(ind%2)-1)/arb(3).sqrt())/2)/(2*N)
        q//=base[j]
    a,L,ku,kv,cu,cv=nodes
    P0=a*a;H=1-P0;d=1-z*H;Z=z*P0/d;e=1-L*L
    A=(arb(0),arb(0),arb(1));B=(2*(Z*(1-Z)).sqrt(),arb(0),1-2*Z)
    K,wk=rotor((A,B),ki,ku,kv)
    A0=pull(A,K,L);B0=pull(B,K,L)
    C,wc=rotor((A,B,K,A0,B0),ci,cu,cv);D=minus(C)
    r=P([0,1]);F=(1+r)*(1+r*d)
    S=r*(z*H**2);U=r*(1+r)*(d*H);W=(1+r*d)*H;M=F*P0
    Ua=U*(1-e*ang(A,K));Wb=W*(1-e*ang(B,K))
    k=(U*(e*ang(A,K)),W*(e*ang(B,K)),M*(e*ang(C,K)),M*(e*ang(D,K)))
    real=(S,Ua*ang(A0,C),Ua*ang(A0,D),k[0],Wb*ang(B0,C),Wb*ang(B0,D),k[1],M*L**2,k[2],k[3])
    born=(S,U*ang(A,C),U*ang(A,D),W*ang(B,C),W*ang(B,D),M)
    for p in (real,born):
        assert all((sum(p)-F)[i].contains(0)for i in range(3))
    return dict(real=real,born=born,k=k,H=H,P=P0,d=d,e=e),wk*wc,4*a*L
def node(z,N,number,bits=480,shift=0):
    for prec in (bits,bits*2,bits*4):
        with ctx.workprec(prec):
            s,w,m=event(z,N,number,shift)
            try:values=total(s)
            except ArithmeticError:continue
            limit=256*arb(N).sqrt()
            v=[(x*w).min(limit).max(-limit)*m for x in values]
            if all(y.is_finite() and y.rel_one_accuracy_bits()>=110 for y in v):return v
    raise ArithmeticError('unresolved evaluation',z,N,number)
def finite(z,N=1,bits=480):
    start=time.time()
    with ctx.workprec(bits):
        count=160*N**6
        sums=[arb(0)]*3
        for j in range(count):
            val=node(z,N,j,bits)
            for i,x in enumerate(val):sums[i]+=x
        return dict(z=z,N=N,count=count,bits=bits,seconds=time.time()-start,
                    values={c:(x/count).str(32)for c,x in zip((*CHANNELS,'total'),[*sums,sum(sums)])})
if __name__=='__main__':
    report=[]
    for z in ('0.5','0.37'):
        row=finite(z)
        print(row,flush=True)
        report.append(row)
        (ROOT/'results/v20srr_arb.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
