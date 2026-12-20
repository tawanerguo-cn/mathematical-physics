"""Compare the v12 two-leg subtraction to the v20 one-loop splitting route."""
import json
import sympy as s
from v20hardpole import read,RES
from v20hardpole_rv import F,N,f,A,B,H,Z,V,b,hq,hg,S,L,colors,kernel

def cut(u,n=4):
    return sum(x*b**j for (j,),x in s.Poly(u,b).terms() if j<n).expand()
def inv(a,m,n=4):
    return sum((-m*b)**k/s.Integer(a)**(k+1)for k in range(n))
def rates():
    k=1-Z*b**2/2+V*b**3/3
    g2=1+2*Z*b*b-8*V*b**3/3
    Y=1-Z*b*b+2*V*b**3
    B22=cut((1-4*Z*b*b+16*V*b**3)*inv(1,4))
    new=[cut(B22*(1+b*(5+b)/2)-g2),
         cut(B22*(1+2*b+b*(1+2*b)*inv(3,4)/2)-g2),
         cut(b*B22*(1-(1+2*b)*inv(1,1)*inv(3,4)))]
    old=[cut(2*(Y-1)+b*(b-3)*Y*inv(1,2)/2),
         cut(2*(Y-1)+b*Y*inv(1,2)*(-2+(1+b)*inv(3,2)/2)),
         cut(b*Y*inv(1,2)*(1-inv(3,2)))]
    return [[cut(2*k*x/b,3)for x in t]for t in (new,old)]

def elementary(top,nxt):
    """Angular high poles in the log/dilog basis. v17 uses epsilon."""
    basis=read('v17check')
    t,q,h,g=s.symbols('t q h g')
    beta=(11*N-4*f)/3
    hard={
      'RR':[(-1)**j*sum(s.sympify(x)*y for x,y in zip(r,colors))
            for j,r in enumerate(basis['hard_weights'])],
      'RV':[top,nxt],
      'UV':[s.S.Zero,beta*S],
      'VV':[S**2/2,S*(L-3*F-beta/2)-3*S*beta/8]}
    rows={}
    for key,(u,v) in hard.items():
        assert s.expand(v).coeff(A)==s.expand(v).coeff(B)
        y=t*v.subs({A:0,B:0,H:0})+s.expand(v).coeff(A)*g+s.expand(v).coeff(H)*h
        p=[s.Poly(x,F,N,f)for x in (u*t,u*(h+g-q)+y)]
        rows[key]=[[x.coeff_monomial(c)for x in p]for c in colors]+[[s.S.Zero]*2]
    for i in range(7):
        for j in range(2):
            assert not s.expand(sum(r[i][j]for r in rows.values()))
    return dict(basis=dict(zip(('t','q','h','g'),basis['basis'])),
                notation='L=log(z), M=log(1-z), D=Li_2(z). Color first, b^-4 and b^-3.',
                cuts={k:[[str(x)for x in r]for r in v]for k,v in rows.items()})

def run(save=False):
    new,old=rates()
    K=[x-y for x,y in zip(new,old)]
    assert all(not x.coeff(b,0)for x in K)
    w=-3*F-11*N/6
    P=w*(S+N/2)+2*f*(S+(2*F-N)/2)/3
    W=S**2+b*(2*S*L+P)
    G=S+b*(L+w)
    D=2*f*b/3
    delta=cut((Z*b*b-2*V*b**3/3)*W+b*((F*K[0]+N*K[1]+f*K[2])*G+2*F*K[0]*D))
    oldtab=read('v12pair')
    v=read('v20virt')['terms']
    hf1,ha1=s.symbols('hF1 hA1')
    base=dict(CA=N,CF=F,h0=hq,h1=-hf1,g0=hg,g1=-ha1)
    for left,right,sign in [('rr3','RR_minus_I4',-1),('rv3','RV_plus_I4',1)]:
        for i in range(4):
            t=sum(s.sympify(q)*c for q,c in zip(v[left][i],colors))
            alt=(-1)**i*s.sympify(oldtab[right][i],locals=base)
            assert s.expand(t-alt-sign*delta.coeff(b,i))==0,(left,i)
    # No total-cancellation relation or VV input is needed in this comparison.
    J=L-3*F-(11*N-4*f)/6
    top=-S**2-N*S/4
    nxt=-S*(J+L-3*F)-N*L/2+3*F*N/2+11*N*N/12+(N-2*F)*f/3
    stripped=[]
    for i,ans in enumerate((top,nxt)):
        check=sum(x*c for x,c in zip(kernel()[i],colors))
        assert s.expand(check-ans)==0
        r=sum(s.sympify(q)*c for q,c in zip(v['rv3'][i],colors))
        bare=r-W.coeff(b,i)
        if i:
            bare-=(sum(y.coeff(b,0)*c for y,c in zip(new,(F,N,f)))+(11*N-4*f)/3)*S
        assert s.expand(bare-ans)==0
        stripped.append(str(s.factor(ans)))
    from mpmath import mp
    import numpy as np
    from v20hardpole import matrices
    with mp.workdps(60):
        zero=np.full((6,4),mp.zero,dtype=object)
        tree=zero.copy()
        tree[0,0]=mp.one
        for use_old,a in ((True,old),(False,new)):
            m=matrices(zero,tree,old=use_old)[1]
            for j,c in zip((0,1,3),a):
                for l in range(3):
                    x=mp.mpf(str(c.coeff(b,l).subs({Z:s.zeta(2),V:s.zeta(3)}).evalf(65)))
                    assert abs(x-m[j,1+l])<mp.mpf('1e-55')
    out=dict(scope="b=-epsilon. All rows strip F times the d-dimensional tree and measurement.",
             labels=['F','N','f'],rate_new=list(map(str,new)),rate_old=list(map(str,old)),
             W_leading=str(W),I4prime_minus_I4=[str(s.factor(delta.coeff(b,k)))for k in range(4)],
             raw_RV_leading=stripped,v12_RR_to_v20_rr3_all_zero=True,
             v12_RV_to_v20_rv3_all_zero=True,scalar_identities_checked=48,
             elementary=elementary(top,nxt))
    if save:(RES/'v20hardpole_exact.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print(json.dumps(out,indent=1))

if __name__=='__main__':
    import sys
    run('--save' in sys.argv)
