"""Arb interior witness for a logarithmically divergent second moment.
The singular dot product is imposed geometrically, not by rounding."""
import itertools as it,json
from flint import arb as R,ctx
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def dot(v,w):return sum(x*y for x,y in zip(v,w))
def s(v,w):return 4*v[-1]*w[-1]-2*dot(v,w)
def add(*v):return tuple(map(sum,zip(*v)))
def mul(a,v):return tuple(a*b for b in v)
def coeff(u,v,w):
    S=u+v+w;u,v,w=u/S,v/S,w/S
    b=v/(u+v);r=(1+4*b*(1-b)*u*v/w).sqrt()
    return (1+r+v*(1+r-2*b)/(u+w))/2,b,(1-r+u*(1-r-2*b)/(v+w))/2
def D(i,j,k):
    a,b,c=coeff(s(i,j),s(j,k),s(i,k))
    return add(mul(a,i),mul(b,j),mul(c,k)),add(mul(1-a,i),mul(1-b,j),mul(1-c,k))
def CS(i,j,k):
    a=s(i,j)/(s(i,k)+s(j,k))
    return add(i,j,mul(-a,k)),mul(1+a,k)
def double(i,j,k,l):
    A,B,C,D,E,F=s(i,j),s(i,k),s(j,l),s(k,l),s(j,k),s(i,l)
    S=A+B+C+D+E+F
    r=(C+E)/(A+C+E);q=D/(B+D+E)
    h=1+(r-q)**2*(F**2*E**2+A**2*D**2+B**2*C**2-2*(F*A*D*E+F*B*C*E+A*B*C*D))/(F*S)**2
    h+=((r*(1-q)+q*(1-r))*2*(F*A*D+F*B*C-F**2*E)+4*r*(1-r)*F*A*C+4*q*(1-q)*F*B*D)/(F*F*S)
    assert h>0
    x=((1+h.sqrt())*S-(2*C+E)*r-(2*D+E)*q+(A*D-B*C)*(r-q)/F)/(2*(F+A+B))
    y=((1-h.sqrt())*S-(2*A+E)*r-(2*B+E)*q-(A*D-B*C)*(r-q)/F)/(2*(F+C+D))
    p=add(mul(x,i),mul(r,j),mul(q,k),mul(y,l))
    return p,add(i,j,k,l,mul(-1,p))
def witness():
    X=R(37)/100
    I=mul(R(1)/6,(0,0,1,1));K=mul(R(1)/6,(0,0,-1,1))
    G=mul(R(4)/3,(1,0,0,1));L=mul(R(3)/50,(3,4,0,5))
    lo,hi=R(0),R(1)
    def h(t):
        a,b,c=coeff(X*t,X*(1-t),1-X)
        return t*a+(1-t)*c
    for _ in range(180):
        u=(lo+hi)/2
        if h(u)>R(1)/5:hi=u
        else:lo=u
    assert h(lo)<R(1)/5 and h(hi)>R(1)/5
    t=lo.union(hi);a,b,c=coeff(X*t,X*(1-t),1-X)
    j=mul(X/30,(4,0,3,5))
    v=b*t*X+c*(1-X)
    i=add(mul(1-X*(1-t)-v,I),mul(v,K),mul(-X*(b-c)/(a-c)/30,(4,0,0,0)))
    k=add(I,K,mul(-1,i),mul(-1,j))
    Q=add(i,L,j,k,G)
    norm=(s(Q,Q)/2).sqrt()
    def to_cm(p):
        p=mul(1/norm,p)
        v=mul(1/norm,Q)
        g=dot(v[:-1],p[:-1])
        return add(p[:-1],mul(g/(v[-1]+1)-p[-1],v[:-1]))+(p[-1]*v[-1]-g,)
    return tuple(map(to_cm,[i,L,j,k,G])),str(t)
def turn(p):
    i,j=p[0],p[2]
    P=add(i,j);u=P[:-1]
    v=add(mul(2*dot(u,i[:-1])/dot(u,u),u),mul(-1,i[:-1]))+(i[-1],)
    return (v,p[1],add(P,mul(-1,v)),p[3],p[4])
def check(p):
    check_min={}
    def addmin(tag,v):
        assert v>R('1e-30'),(tag,v)
        check_min[tag]=min(check_min.get(tag,1.),float(v.lower()))
    def pairs(tag,parts):
        for u,v in it.combinations(parts,2):addmin(tag,s(u,v))
    def maps(fn,q):
        for order in it.permutations(range(len(q))):
            i,j,k,*tail=[q[r] for r in order]
            yield order,(*fn(i,j,k),*tail)
    pairs('original',p)
    for q in p:assert s(q,q).contains(0)
    for choice in [D,CS]:
        for order,sub in maps(choice,p):
            pairs(choice.__name__+'1',sub)
            for _,w in maps(choice,sub):pairs(choice.__name__+'2',w)
    for i,j,k,l,m in it.permutations(p):
        u,v=double(i,j,k,l)
        pairs('DAK2',[u,v,m])
    best=[]
    for i,j,k,l in [(0,2,3,4),(1,2,3,4),(0,4,3,2),(1,4,3,2)]:
        a,b,c=p[i],p[j],p[k];I,K=D(a,b,c)
        d=s(K,p[l])*s(I,K)/(s(a,b)*s(b,c))
        best.append(float(d))
    # (v)-(y), (ai)-(aj) after removing duplicate reflected labels
    poles=[]
    for i,j,k,g,l in [(i,j,3,6-j,1-i) for i in (0,1) for j in (2,4)]+[(0,j,1,6-j,3) for j in (2,4)]:
        I,K=D(p[i],p[j],p[k]);m,n=D(I,p[g],K)
        for label,leg in zip('IKmnL',[I,K,m,n,p[l]]):
            y=s(p[j],leg)
            if y.contains(0):poles.append([i+1,j+1,k+1,g+1,l+1,label])
            else:addmin('other_eikonal',y)
    M=s(p[0],p[2])
    same=all(s(p[i],p[j])>M for i,j in it.combinations(range(5),2) if (i,j)!=(0,2))
    return dict(minimum=check_min,best=best,poles=poles,pair13=same)
def run():
    with ctx.workdps(96):
        p,t=witness()
        a=check(p);b=check(turn(p))
        assert a['pair13'] and not b['pair13']
        assert a['minimum']['original']>.006 and min(a['best'])>.3
        assert a['poles']==[[1,3,4,5,2,'m']] and not b['poles']
        return dict(t=t,original=a,half_turn=b)
if __name__=='__main__':
    out=run();print(out)
    (ROOT/'results/v9a_cert.json').write_text(json.dumps(out,indent=1)+'\n')
