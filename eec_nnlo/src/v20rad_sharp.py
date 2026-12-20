"""Shape-dependent strengthening of the common RR radius via the two-triple support property."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20input import getlines,results
from fractions import Fraction as F
from collections import Counter
import json
W=F(11,50);R=F(99,200);T=F(1,2);P=F(3,10)
Z=F(1,200)
def verify():
    vals={}
    def pos(s,v):
        assert v>0,(s,v)
        vals[s]=str(v)
    d=T/4;D=1-d*d;s=R/2
    xi=W/R;nu=R/T;k=T*xi
    small=F(13,50);h=F(1,4)
    pos('hard_slope',1-5*xi**2)
    pos('hard_complex_s',small**2-R**2/5)
    pos('no_01i',h-W)
    pos('hard_internal',(1-W)**2-(small+W)**2)
    pos('hard_internal0',1-small*small-W*W)
    pos('hard_mass23',(1-R)**2)
    pos('soft_mass23',(1-nu)**2)
    pos('soft_mass0ij',1-(R+T)**2)
    pos('soft_total0',1-s*s-W**2-(R+T)**2/4)
    pos('soft_total1',(1-W)**2-(s+d*W)**2-(R+T)**2/4)
    pos('soft_small',1-2*T*xi-(1+T*T)*xi**2)
    pos('soft_large',1-T-T*T)
    pos('soft_middle',1-2*k-k*k)
    pos('soft_pair',1-k)
    err=F(13,50)
    pos('external_relative',err-(s+T/2*F(41,40))**2)
    assert F(41,40)**2>=1+W**2
    pos('external_no_hard',err-(s+T*W)**2)
    pos('external_Q',1-T**2-W**2-err)
    pos('external_Q_complex',1-T**2-P*(1+W**2+err))
    H=F(12,100);Y=F(162,100);A=F(46,100);q=F(1,5)
    v=small**2+W**2
    pos('B0',H-v);pos('B0_soft',H-s*s-W*W)
    assert F(26,25)**2>1+small**2
    pos('B1',Y-(F(26,25)+W)**2)
    pos('B1_soft',Y-W**2-(1+W)**2-(s+d*W)**2)
    pos('B1_soft_fixed_r',Y-W**2-(1+W)**2-(small+d*W)**2)
    pos('B1_soft_real',(1-W)**2-(small+d*W)**2-W**2)
    pos('projection',A-F(343,1000)-v)
    assert F(343,1000)**2>v and F(77,100)**2>F(16,27)
    pos('soft_projection',A-s*s-W*W-(d*d+2*d*s+F(77,100)*W+(d*s+W)**2)/D)
    pos('soft_real_part',q-s*s-W*W-(d*d+2*d*s+(d*s)**2)/D)
    pos('soft_soft_remainder',D-2*W-2*d*s*W-W*W)
    def g(p,X,Y):return p/((1+X*p)*(1+Y*p))
    def outer(w,s):
        h=1+s*s
        return w*w/((1+h)*(1+2*h)+(2+6*h)*w*w)
    radii={
        'central_complex':D*W**2*P*(1-P-P*A)/((1+P)*(1-P+P*H)*(1+Y*P)),
        'central_real': D*W**2*(1-q)*min(g(P,1+H,Y),g(1,1+H,Y)),
        'central_outer':outer(W,small)}
    pos('complex_nonzero',1-P*(1+A))
    for name,lo,hi,w,p,up in [('medium',small,F(2,5),F(51,200),F(1,4),F(27,25)),
                         ('wide',F(2,5),F(1),F(7,20),F(9,50),F(99,70))]:
        assert w<lo and up**2>1+hi**2
        X=1+hi**2+w**2;B=(up+w)**2
        pos(name+'_complex',1-p*B)
        pos(name+'_real',1-w*w)
        pos(name+'_triple',(1-w)**2-2*w*w)
        radii[name+'_near']=w*w*(1-p*X)*g(p,X,B)
        radii[name+'_far']=w*w*(1-w*w)*min(g(p,X,B),g(1,X,B))
        radii[name+'_outer']=outer(w,hi)
    for s,r in radii.items():pos(s,r-Z)
    return dict(radius=str(Z),bounds={s:str(r)for s,r in radii.items()},decimal={s:float(r)for s,r in radii.items()},slack=vals)
def exchange(mask):return mask^3 if mask&3 in (1,2)else mask
def audit():
    c=Counter();switch=[]
    for i,(e,m,v)in enumerate(getlines('MRR')):
        tt={j for j in e if j.bit_count()==3}
        assert len(tt)<=2
        c[len(tt)]+=1
        if any(t&3==3 for t in tt)and any(t&3==2 for t in tt):
            switch.append(i);tt={exchange(t)for t in tt}
        assert not any(t&3==3 for t in tt)or not any(t&3==2 for t in tt)
    assert sum(c.values())==630
    return dict(triples=dict(c),exchanged=switch)
if __name__=='__main__':
    ans=verify();print(ans['decimal'])
    ans.update(audit());print(ans['triples'],len(ans['exchanged']))
    (results/'v20rad_RR_sharp.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')

