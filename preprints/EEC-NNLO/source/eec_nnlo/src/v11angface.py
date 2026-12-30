"""AP subtraction of all isolated angular poles, CDR parent evaluation."""
from v9cone_face import parent,mass,P,Pwrap,average,mpq
from v11ang import *
import mpmath as mp
def face(full=True):
    mp.mp.dps=45
    g=1-2*T
    norm=a*Q(2,3)
    H=c+b*(1-g)/3;t=c/H
    U=a/2+S/3
    y=P([b*(2+g)/6,-b/6])
    d=3*(1-g*g)
    args=list(map(Pwrap,[t,H,U,U,y,P([b*(2+g)/3])-y,S/3]))
    assert sum(args[1:])==P([1])
    def calc(v):
        out=[P([]),P([])]
        for e,w in v.terms():
            if e[7]<2:
                out[e[7]]+=w*prod(q**int(i)for q,i in zip(args,e[:7])if i)
        return out
    p=parent()
    mm={m:calc(mass(m))[0]for v in p.values()for F in v for m in F}
    vals={}
    for k,tab in p.items():
        r=[(calc(q),[mm[m]for m in F])for F,q in tab.items()]
        v0=lambda h:average([(q[0],e)for q,e in r if q[0]],d,h)[0]
        v1=average([(q[1],e)for q,e in r if q[1]],d,Q(1))[0]
        u=v0(Q(1));dh=Q(1,10**9)
        w=(v0(1+dh)-v0(1-dh))/(2*mpq(dh)) if full else 0
        f=6/mpq(norm*t*(1-t))
        # b=h-1, epsilon=-b. divide by h. 1/B(h,h)=1+2*b+...
        vals[k]=[float(f*u),float(f*(u+w-v1))]
        print(k,vals[k],flush=True)
    vals['S']=[0.,0.]
    return vals
if __name__=='__main__':
    out=face()
    (root/'results/v11angface.json').write_text(json.dumps(out,indent=1)+'\n')
