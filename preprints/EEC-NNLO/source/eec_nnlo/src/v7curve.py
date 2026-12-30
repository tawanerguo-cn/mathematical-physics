"""Exact conditional four-leg pole and residual Gram discriminant. Not a global genus claim."""
from v7az import *
from itertools import permutations
from v7reduce import hermite
def system(shape):
    z,S,r,q,h=shape
    T=z*S/(1-z+z*S);b=1-z*(1-S)
    d=[x*y/T for x,y in zip(r,q)]
    t=v;L=1/T-1
    u=(r[0]+r[1])*(q[0]+q[1])/T-h[0]
    d1=4*t*d[0]-(t+d[0]-d[1])**2
    d2=4*t*d[2]-(L-t-d[2])**2
    disc=(1+b*r[2]*q[2]-b*T*t)**2-4*b*r[2]*q[2]
    assert d1(u)>0 and d2(u)>0 and disc(u)>0
    A=Fibre((0,1),*shape)
    H=A.H
    assert z*A.mass(15)==-r[2]*H**2+(1+b*r[2]*q[2]-b*T*u)*H-b*q[2]
    assert (z*A.mass(15)).discriminant()==H[1]**2*disc(u)
    assert (d1*d2*disc).degree()==6 and (d1*d2*disc).gcd((d1*d2*disc).derivative())==one
    return u,d1,d2,disc
def odd(shape):
    from v7reduce import decode
    z,S,r,q,h=shape
    k,mid,w,t,*_=orbit(shape,0)
    states=[]
    for x in (mid-w.sqrt(),mid+w.sqrt()):
        assert k==1
        states.append((z,S,r,q,[h[0],x,1-h[0]-x]))
    assert shape in states
    A=Fibre((0,1),*shape)
    f=A.mass(15).factor()[1][0][0]
    assert f.degree()==2
    fk=key(f)
    total=defaultdict(lambda:defaultdict(P));symmetric=defaultdict(lambda:defaultdict(P))
    for src in ('RRg','RRi','RRs','RRq'):
        blocks=[(c,P([u(0)]),ext,p) for c,u,ext,p in rrblocks(src) if u(0)]
        for pair in terms(5):
            rest=tuple(i for i in range(5) if i not in pair)
            for perm in permutations(rest):
                mask=31-(1<<perm[-1])
                sub=[b for b in blocks if mask in b[2]]
                if not sub:continue
                for tag in (pair,pair[::-1]):
                    for s in states:
                        # v, r, q are held fixed. Only the labels inserted in each trace are changed.
                        a=Fibre((0,1),*s)
                        labels=tag+perm
                        a.masslist={j:a.mass(sum(1<<i for i,n in enumerate(labels) if j>>n&1)) for j in a.masslist}
                        a.polys=[a.polys[a.edges.index(tuple(sorted((labels.index(i),labels.index(j)))))] for i,j in a.edges]
                        assert a.masslist[mask]==A.mass(15)
                        for c,tab in a.tree(sub).items():
                            for (f0,j,k),p in tab.items():
                                if f0==fk:
                                    symmetric[s[-1][1],c][f0,j,k]+=p/12
                                    if tag==pair and perm==rest:total[s[-1][1],c][f0,j,k]+=p
        print(src,flush=True)
    stored=json.loads((root/'results/v7energy5.json').read_text())
    result={}
    for c in stored['colors']:
        residues=[]
        for s in states:
            y=total[s[-1][1],c]
            den,a,_=hermite(y,A.H)
            p=aggregate(a,Q(0)).get((fk,1),P())/den(0)
            if s==shape:
                saved=stored['colors'][c]
                assert p==aggregate(decode(saved['simple']),Q(0)).get((fk,1),P())/Q(saved['D'][0])
            residues.append(p)
        b=sum(residues)/2
        num=2*b[0]-b[1]*f[1]/f[2]
        rsum=P()
        for s in states:
            den,a,_=hermite(symmetric[s[-1][1],c],A.H)
            rsum+=aggregate(a,Q(0)).get((fk,1),P())/den(0)/2
        value=2*rsum[0]-rsum[1]*f[1]/f[2]
        result[c]=dict(numerator=str(num),zero=not num,full_permutation_average=str(value),average_zero=not value)
        print(c,mp.nstr(real(num),12),mp.nstr(real(value),12),flush=True)
    return result
if __name__=='__main__':
    shape=sample(5);t,d1,d2,d3=system(shape)
    p=Fibre((0,1),*shape).mass(15).factor()[1][0][0]
    obj=dict(t=str(t),D1=str(d1),D2=str(d2),D3=str(d3),sextic=str(d1*d2*d3),pole=str(p),
      residue_difference_times_sqrt_discriminant=odd(shape),note='Fixed transverse radial coordinate. No inference of irreducibility in the physical sum.')
    (root/'results/v7curve.json').write_text(json.dumps(obj,indent=1)+'\n')
