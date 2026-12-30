"""Open two-gluon current and the rational transverse vertex, no couplings."""
import numpy as np, hashlib,re
from abrr_tree import gamma,e,bar,spin,sl,dot,inv,basis
from singlet_born import sample
from amplitude_antenna import read_member

def helicity(p,photon=None,g3=None,g4=None):
    p1,p2,a,b=p
    k=a+b;w=dot(k,k)
    q,r=bar(p1),spin(p2)
    def D(h):return sl(h)/dot(h,h)
    if photon is None:photon=e[1:]
    if g3 is None:g3=basis(a)
    if g4 is None:g4=basis(b)
    vals=[]
    for h in photon:
        H=sl(h)
        J=q@(gamma@D(p1+k)@H+H@D(-p2-k)@gamma)@r
        def ct(v):return sum(s*t for s,t in zip(v*[1,-1,-1,-1],J))
        def order(A,B,v,u):
            return q@(A@D(p1+v)@B@D(p1+k)@H + A@D(p1+v)@H@D(-p2-u)@B + H@D(-p2-k)@A@D(-p2-u)@B)@r
        for v in g3:
            for u in g4:
                F,G=sl(v),sl(u)
                P=order(F,G,a,b);R=order(G,F,b,a)
                V=ct((a-b)*dot(v,u)+(dot(a+2*b,v))*u-dot(2*a+b,u)*v)/w
                W=ct(a-b)*(dot(v,u)-2*dot(v,b)*dot(u,a)/w)/w
                vals.append((P-V,R+V,W))
    return np.array(vals)
def contraction(p):
    A,B,C=helicity(p).transpose(1,0,2,3).reshape(3,-1)
    return np.vdot(A,C).real,np.vdot(B,C).real

def source(repair=False):
    raw=read_member('src/Zqq/virtZQ.f')
    assert hashlib.sha256(raw).hexdigest()=='8588bb0bab37633e4ef760766fe07591358db8b9c8bc818fff9884693efa0432'
    s=raw.decode().split('      function LNF(')[1].split('      return')[0].lower()
    lines=[]
    for line in s.splitlines()[1:]:
        if len(line)<7:continue
        if line[5]==' ':
            if re.match(r' *(?:lnf|s[12]34) *=',line):lines.append(line[6:].strip())
        else:lines[-1]+=line[6:].strip()
    s='\n'.join(lines).replace('d0','')
    if repair:s=s.replace('7**s12','7*s12')
    return s
def reference(sym=False,repair=False):
    code=compile(source(repair),'LNF','exec')
    def run(a,b,c,d,h,f):
        env=dict(s12=a,s13=b,s14=c,s23=d,s24=h,s34=f)
        exec(code,{'__builtins__':{}},env)
        return env['lnf']/16
    if not sym:return run
    return lambda a,b,c,d,h,f:(run(a,b,c,d,h,f)+run(a,c,b,h,d,f))/2
if __name__=='__main__':
    print(source()[:230])
    for i in range(12):
        p=sample(i)
        L,R=contraction(p)
        v=inv(p)
        x=reference(False,True)(*v)
        y=reference(True,True)(*v)
        print(i,'L,R,X,Y',L,R,x,y,'ratios x/L,y/(L-R)',x/L,y/(L-R),'orig',reference(True,False)(*v))
