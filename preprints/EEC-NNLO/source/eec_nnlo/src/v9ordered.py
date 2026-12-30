"""One ordered sector of the full spin-averaged triple splitting kernels."""
from v9shape import *
def sub0(q):
    # x,y,z = 1,t,tu divided by D. b = -epsilon, variables x,y,e now stand for t,u,b.
    D=1+x+x*y
    n=max(k[5]+k[6] for k,w in q.terms())
    return sum((D**(n-k[5]-k[6])*x**k[6]*(-e)**k[10]*w for k,w in q.terms()),O),D**n
def reduce0(p,d):
    if not p:return O,I
    l,r=sub0(p);t,m=sub0(d)
    a,b=red(l*m*x*x*y*e,t*r*(1+x+x*y)**3)
    w=b.subs({5:0,6:0,10:0}).leading_coefficient()
    if not w:print('irregular',b.factor());raise ValueError()
    return a/w,b/w
def prepare():
    raw=json.loads((root/'results/v9shape.json').read_text())
    out={}
    for key,q in raw.items():
        arr=[]
        for j,pair in enumerate(q['full']):
            p,d=map(read,pair)
            if j!=3:
                # divide by 1-R (R = cosine squared)
                i=[z,y,x][j]
                p*= (1-x)*(1-y)*(1-z)/(1-i)
                d*=i
            p,d=reduce0(p,d)
            print(key,j,len(p),d.factor())
            arr.append([str(p),str(d)])
        out[key]=arr
    return out
if __name__=='__main__':(root/'results/v9ordered.json').write_text(json.dumps(prepare(),indent=1)+'\n')
