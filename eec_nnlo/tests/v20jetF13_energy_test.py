"""Energy IBP at rational points, normalization, and the two independent lower tables."""
from v20jetF13_sum import *
from v20jetF13_fifth import prepare5
from v20rayaudit import audit
from math import prod

def audit_triple():
    checks=[]
    for t in load('v20jetF13_triangle')+load('v20jetF13_fifth'):
        I,J,c=tuple(t['I']),tuple(t['J']),t['color']
        S=Triangle(I,J)
        D,A,O=S.D,S.expression(c),S.order
        if J==(5,):D,A,O=prepare5(2,S,A)
        rays=audit(D,A,O,False)
        assert not any(m==0 and v<=0 for ray,m,v in rays)
        checks.append(dict(I=I,J=J,c=c,records=t['count'],rays=len(rays)))
    return checks
def check():
    pts=[((2,3,5,7),(4,7,3,9,11),Q(1,7)),((11,3,7,5),(12,2,8,5,9),Q(-1,11))]
    for c in range(3):
        T=lowers(c)
        for xs,ds,b in pts:
            x,y,r,s=X=tuple(map(Q,xs))
            e,g,k,f,z=D=tuple(map(Q,ds))
            sigma=x+y+r+s;J=y+s
            A=x*r*e+x*s*g+r*s*z
            W=A+x*y+y*r*k+y*s*f
            def value(I,U,l,P,L,w):
                Z=prod((A if i==13 else W for i in I),start=Q(1))
                Z*=prod((sigma if i==15 else J for i in U),start=Q(1))
                return w*b**l*prod(j**v for j,v in zip(X+D,P+L))/Z
            branch=sum(value(I,U,l,P,L,w)for (I,p,U),V in T.items()for l,P,L,w,idx in V)
            source=0
            for l,P,L,w,idx in cases(c)[original]:
                P=(*P[:2],P[3],P[2]);L=(L[1],L[0],L[3],L[2],L[4])
                R=2+P[1]+P[3]+4*b
                div=R-(5+8*b)*J/sigma+x*r*e/A+(x*r*e-y*s*f)/W
                source+=value((13,15),(10,),l,P,L,w)*(1-div/R)
            assert branch==denominator(b)*source
    rows=load('v20jetF13_sum')['rows']
    assert [r for r in rows if r['edges']==[0,1,2]]==json.loads(json.dumps(sixth()))
    scans=audit_triple()
    assert sum(q['records']for q in scans)==956
    (results/'v20jetF13_energy_check.json').write_text(json.dumps(dict(energy_points=pts_as_text(pts),colors=3,audit=scans),indent=1)+'\n',encoding='utf8')
    print('energy IBP checked exactly and angular audit passed')
def pts_as_text(pts):return [[x,d,str(b)]for x,d,b in pts]
if __name__=='__main__':check()
