"""Uniform collars in the active angular variables. All decisions are rational."""
from fractions import Fraction as F
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20input import results
import json
E=F(1,1<<40)
K=1+F(1,1<<30)
def certificate():
    slack={}
    def pos(tag,v):
        assert v>0,(tag,v)
        slack[tag]=str(v)
    pos('inflation',K-(1+E)**8)
    pos('collar',(1-E)**128-F(1,2))
    R=F(99,200);T=F(1,2);P=F(3,10);h=F(11,50);W=K*h
    xi=K*h/R;nu=K*R/T;k=T*xi
    s=K*R/2;d=K*T/4;D=1-d*d;r=K*R;t=K*T;small=F(13,50);err=F(26,100)
    U=K*P
    # 1-sqrt(5)*xi > 1/256; the other two-body roots have a larger relative gap.
    pos('hard_root',(1-F(1,256))**2-5*xi*xi)
    pos('hard_support',small**2-r*r/5)
    pos('hard_no_01i',small-K/4)
    pos('hard_no_01i_gap',1-4*W-F(1,256))
    pos('hard_23_gap',1-r-F(1,256))
    pos('hard_real_proj',(1-W)**2-(small+W)**2-F(1,10))
    pos('soft_23_gap',1-nu-F(1,256))
    pos('soft_0ij',1-(r+t)**2-F(1,128))
    pos('soft_total0',1-s*s-W*W-(r+t)**2/4-F(1,8))
    pos('soft_total1',(1-W)**2-(s+d*W)**2-(r+t)**2/4-F(1,8))
    pos('soft_small',1-2*t*xi-(1+t*t)*xi*xi-F(1,8))
    pos('soft_large',1-t-t*t-F(1,8))
    pos('soft_middle',1-2*k-k*k-F(1,8))
    pos('soft_r_real',1-(1+t*t)*xi*xi-F(1,8))
    pos('soft_pair',1-k-F(1,2))
    pos('soft_ext1',err-(s+t*F(41,80))**2)
    pos('soft_ext2',err-(s+t*W)**2)
    pos('soft_ext3',1-t*t-W*W-err-F(1,4))
    pos('soft_ext4',1-t*t-U*(1+W*W+err)-F(1,4))
    H=F(12,100);Y=F(162,100);delta=F(46,100);q=F(1,5)
    v=small**2+W**2
    pos('B0',H-v)
    pos('B1',Y-(F(26,25)+W)**2)
    pos('B1_soft',Y-W**2-(1+W)**2-(small+d*W)**2)
    pos('B1_soft_re',(1-W)**2-W**2-(small+d*W)**2)
    assert F(41,40)**2>1+W**2 and F(26,25)**2>1+small**2
    assert F(343,1000)**2>v and F(77,100)**2>F(16,27)
    pos('projection',delta-F(343,1000)-v)
    pos('soft_projection',delta-s*s-W*W-(d*d+2*d*s+F(77,100)*W+(d*s+W)**2)/D)
    pos('soft_real',q-s*s-W*W-(d*d+2*d*s+(d*s)**2)/D)
    pos('soft_remainder',D-2*W-2*d*s*W-W*W)
    def g(x,A,B):return x/((1+A*x)*(1+B*x))
    pos('center_complex',D*h*h*P*(1-U-U*delta)/((1+U)*(1-U+U*H)*(1+Y*U))-F(1,200))
    pos('center_real',D*h*h*(1-q)*min(g(P,1+H,Y),g(1,1+H,Y))-F(1,200))
    pos('center_regular',1-U*Y-F(1,4))
    for name,lo,hi,h,p,up,goal in [('medium',small,F(2,5),F(51,200),F(1,4),F(27,25),200),
                       ('wide',F(2,5),F(1),F(7,20),F(9,50),F(99,70),200),
                       ('rv',F(1),F(0),F(4,9),F(11,40),F(1),60)]:
        W=K*h;U=K*p
        assert up*up>=1+hi*hi
        X=1+hi*hi+W*W;B=(up+W)**2
        pos(name+'_root',1-W/lo-F(1,256))
        pos(name+'_regular',1-U*B-F(1,4))
        pos(name+'_complex',h*h*(1-U*X)*P0(p,U,X,B)-F(1,goal))
        pos(name+'_real',h*h*(1-W*W)*min(g(p,X,B),g(1,X,B))-F(1,goal))
        if name!='rv':pos(name+'_triple',(1-W)**2-2*W*W-F(1,8))
    V=K*F(2,3);X=1+W*W;Y=(1+W)**2
    pos('rv_pair',(1-W)**2-W*W/F(2,3)-F(1,128))
    pos('rv_eta',1-V/4-F(4,5))
    for q,B,label in [(U,1-U*X,'complex'),(F(1),1-X/4+F(1,4),'real')]:
        C=B-V*(1+q*X)/4-q*(W*W+V*Y)/(4-V)
        pos('rv_cross_'+label,C-F(1,12))
    return {'epsilon':str(E),'inflation':str(K),'checks':len(slack),'slack':slack}
def P0(p,U,X,B):
    return p/((1+U*X)*(1+U*B))
if __name__=='__main__':
    out=certificate()
    print('positive margins',out['checks'])
    (results/'v20rad_bound_domains.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

