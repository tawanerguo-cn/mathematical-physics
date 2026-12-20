"""Direct-angle common RR chart. Row normalization omits N5, includes the unordered-pair factor.
tags have order,pair of half-turns,polar swap,half-cube flags.
"""
from v9ellfan import chart,charts,group,root,zero,dot
from mpmath import mp
from itertools import combinations
import json,random
def physical(z,h,tag,y):
    order,parity,swapped,signs=tag
    chi=2*mp.asin(mp.sqrt(z))
    a,v,w,x,b,p,q,u=[(1-r/2 if j else r/2) for r,j in zip(y,signs)]
    al=a*chi
    T=mp.sin(al/2)**2;S=(1-z)*T/(z*(1-T));L=1-S
    H0=1-z*L;H=H0+z*L*v
    V=v*(1-v)
    # Order the angles modulo pi. The energy and direction of the measured legs stay fixed.
    j=order.index(0)
    M=mp.pi-al
    if j==0:angle=[al,al+M*x,al+M*(x+(1-x)*b)];jac=M*M*(1-x)
    if j==1:angle=[al*x,al,al+M*b];jac=al*M
    if j==2:angle=[al*x,al*(x+(1-x)*b),al];jac=al*al*(1-x)
    f,g=[angle[order.index(i+1)]+mp.pi*k for i,k in enumerate(parity)]
    m,n=mp.pi*p/2,mp.pi*(p+(1-p)*q)/2
    if swapped:m,n=n,m
    sn=mp.sin;cs=mp.cos
    A=sn((m-n)/2)**2
    U=A+cs(m)*cs(n)*sn((f-g)/2)**2+sn(m)*sn(n)*u
    Ua=A+cs(m)*cs(n)*cs((f-g)/2)**2+sn(m)*sn(n)*(1-u)
    D=1-w+w*Ua
    h12=w*(1-w)*U/D;h13=w*Ua/D;h23=1-w
    def axes(B):
        x=w*(sn(m/2)**2+cs(m)*sn((f-B)/2)**2)
        y=(1-w)/D*(sn(n/2)**2+cs(n)*sn((g-B)/2)**2)
        return x,y,1-x-y
    r,l=axes(0),axes(al)
    A=L*v;B=L*H0*(1-v)/H;C=z*L**2*V/H
    edge={(0,1):C,(2,3):S*h12,(2,4):S*h13,(3,4):S*h23}
    for k in range(3):
        edge[0,k+2]=r[k]*A;edge[1,k+2]=l[k]*B
    assert min(edge.values())>0 and abs(sum(edge.values())-1)<mp.eps*100
    assert sum(mp.sqrt(x*y) for x,y in zip(r,l))>=mp.sqrt(1-T)-100*mp.eps
    masses={};renorm={}
    for I in range(3,31):
        if I.bit_count()<2:continue
        masses[I]=sum(x for (i,j),x in edge.items() if I>>i&1 and I>>j&1)
        renorm[I]=masses[I]
        if I&3 and I>>2:
            renorm[I]=sum(x for (i,j),x in edge.items() if I>>i&1 and I>>j&1 and (i<2)==(j<2))
            if I&1:renorm[I]+=A
            if I&2:renorm[I]+=B
    J=chi*(1-z)*mp.sin(al)/(2*z*(1-T)**2)/256
    J*=jac*(mp.pi/2)**2*(1-p)*((2*h-1)/(2*mp.pi))**2
    J*=cs(m)*cs(n)*(sn(m)*sn(n))**(2*h-2)*(u*(1-u))**(h-2)*mp.gamma(2*h-2)/mp.gamma(h-1)**2
    J*=(w*(1-w))**(2*h-1)/D**(2*h)
    J*=L**(1+4*h)*S**(2*h-1)*V**(2*h)/H**(2*h+1)*(z*(1-z))**(h-1)/(2*mp.beta(h,h))
    return masses,renorm,J
def projected(ext,masses,renorm):
    # Choose p4 as recoil. For other choices reorder spectator labels before the pullback.
    W=[mp.fprod(masses[n]/renorm[n] for n in ext if n>>k&1) for k in (2,3,4)]
    D=sum(W)
    replaced=mp.fprod((renorm[n] if n&16 else masses[n]) for n in ext)
    assert D>0
    return 1/(D*replaced),W[2]/D
def verify(n=32):
    mp.dps=175; gen=random.Random(982378)
    tags=list(charts())
    z=mp.mpf(3)/5
    exts=[(5,10,20,24,29,30),(5,13,29,10,26,30),(12,13,29,12,14,30)]
    worst=mp.zero;min_sum=mp.inf
    for i in range(n):
        tag=gen.choice(tags);y=[mp.mpf(gen.randint(11,89))/100 for j in range(8)]
        r=tuple(gen.randrange(3) for j in range(8))
        support,measure,ext,D=chart(*tag)
        order=lambda p:min(dot(a,r) for a in p)
        h=mp.mpf('1.45')
        k=sum((x+(h-1)*d)*order(a) for a,x,d in measure)
        vals=[]
        for scale in ('1e-10','1e-20'):
            t=mp.mpf(scale)
            masses,bar,J=physical(z,h,tag,[x*t**j for x,j in zip(y,r)])
            row=[J/t**k]
            for m,p in ext.items():
                row.append((bar[m] if m&16 else masses[m])/t**(order(p)-order(D)))
            for E in exts:
                a,b=projected(E,masses,bar)
                assert abs(a*mp.fprod(masses[x] for x in E)/b-1)<100*mp.eps
                W=sum(mp.fprod(masses[m]/bar[m] for m in E if m>>j&1) for j in (2,3,4))
                min_sum=min(min_sum,W)
                assert W>=((1-z)/9)**6
                row.append(W)
            vals.append(row)
        worst=max(worst,max(abs(u/v-1) for u,v in zip(*vals)))
    print('asymptotics',n,mp.nstr(worst,7),mp.nstr(min_sum,8),flush=True)
    assert worst<mp.mpf('1e-5')
    return dict(directions=n,max_relative_change=mp.nstr(worst,12),min_partition=mp.nstr(min_sum,16))
if __name__=='__main__':
    (root/'results/v9ellchart.json').write_text(json.dumps(verify(160),indent=1)+'\n')
