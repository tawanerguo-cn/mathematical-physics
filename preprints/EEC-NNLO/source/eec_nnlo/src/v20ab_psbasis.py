"""Extract exact PS projected scalar rational kernels before the detector map."""
from v20ab_ssbasis import *
import sys
def psbase(src):
    p=stabilize(src,load(src))
    if src=='qp':
        b0=sum(q*w for q,w in zip(ker.born(S,A,B,u),spin(True)))
        p={k:f*S*(1-x)**2/2 for k,f in p.items()}
        p['const']-=((-2*(1-x)+(1-x)**2/2)/x+F.make(1)/2)*b0
    else:
        p={k:f*S*x**2/4 for k,f in p.items()}
    return p
AA=t*(r-g*t);BB=t*((1-r)+g*s);UU=t*t*g
HH=1-t*(1+g-r)
def transformP(f):
    Q=math.lcm(*(int(c.denominator) for v,c in f.terms()))
    v=R.from_dict({tuple(map(int,ind)):int(c*Q) for ind,c in f.terms()})
    return v.compose(AA,BB,UU,l),Q
def first(src,raw=None):
    qs=src=='qp'
    p=psbase(src) if raw is None else raw
    sub=l if qs else 1-l
    h=1-sub
    E=UU+h*AA;V=UU+BB+sub*(AA+sh)
    mus=2*UU+BB+sub*AA
    mes=mus+h*(2*AA+sh)
    cs=2*UU*V+h*AA*mus+h*sh*(UU+sub*AA)
    factors={'t':t,'s':s,'R':1-g*t,'l':l,'h':1-l,'E':E//t,'V':V,'md':mus//t,'me':mes,'cs':cs//t,
             'a':r,'b':1+g-r,'m':g,'k':1+g,'X':HH,'A':r-g*t,'d0':(UU+sub*AA)//t,'e1':UU+h*AA+BB+h*sh}
    out={}
    for k,f in p.items():
        st=time.time()
        n,N=transformP(f.n)
        D,Q=transformP(f.d)
        count={}
        for name,poly in factors.items():
            j=0
            while True:
                q,err=divmod(D,poly)
                if err:break
                D=q;j+=1
            if j:count[name]=j
        assert D.is_constant(),(k,len(D),str(D)[:120])
        for name in ('t','s','R','X','A','a','b','m','l','h'):
            poly=factors[name]
            while True:
                q,err=divmod(n,poly)
                if err:break
                n=q;count[name]=count.get(name,0)-1
        print(k,len(n),n.degrees(),N,Q,count,round(time.time()-st,2),flush=True)
        out[k]=(n*Q,count,N*int(D.leading_coefficient()))
    return out
if __name__=='__main__':
    for src in sys.argv[1:]:
        p=psbase(src)
        inspect([p])
        first(src,p)
