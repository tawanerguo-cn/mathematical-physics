"""Check exact old projections before using shifted w moments and repeated poles."""
from v20rfthirteen_tri import *
def check_double():
    # The U and R basis is independently evaluated before testing a squared pole.
    import mpmath as mp
    with mp.workdps(55):
        beta=mp.mpf('1e-6')
        y=mp.mpf('0.3');v=mp.mpf('0.7');x=mp.mpf('0.4')
        z=v*y;q0=1-z
        B=lambda t:z**(-2*beta)*t**(6*beta)*(1-q0*t)**(2*beta)
        t0=(8*z**(-2*beta)*mp.hyp2f1(-2*beta,6*beta,1+6*beta,q0)/6-1)/2
        worst=mp.mpf('0')
        for a in (1-v,1-v*(1-x)):
            R=-4*beta*a*mp.quad(lambda q:B(q)/(1-a*q),[0,1])
            for H,m,t in ((6,0,2),(6,3,2),(6,2,1),(7,1,1),(6,-1,1),(6,-1,2)):
                target=beta*mp.quad(lambda q:B(q)*q**(H-2-m+t)*(1-q0*q)**m/(1-a*q)**t,[0,1])
                value=0
                for (i,k,r,w,u,h),f in W(H,m,t).items():
                    c=sum(mp.mpf(int(g.p))/int(g.q)*beta**j for j,g in enumerate(f.coeffs()))
                    value+=c*(1,t0,R)[i]*q0**k*a**r*z**w*(1-a)**u*(q0-a)**h
                err=abs(target-value)
                worst=max(worst,err)
                assert err<mp.mpf('1e-35'),(a,H,m,t,err)
        print('moving-pole integral check',mp.nstr(worst,5))

def main():
    check_double()
    check_homogeneity()
    import v20jtri_main as original
    import v20jtri_move as moving
    from v20rfbeam_core import angular as beam_angular
    for H,m in product([5],range(4)):
        P=defaultdict(zero)
        for (q,k,a,z,f,g),w in W(H,m,1).items():
            assert z==f==g==0
            P[q,k,a]+=w
        for e in set(P)|set(moving.wm(m)):
            t=P[e]-moving.wm(m).get(e,zero())
            assert all(not t[j]for j in range(8)),(H,m,e,t)
    for i in range(-1,3):
        for j in range(-1,3):
            for k in range(-1,3):
                if i+j>k-1:continue
                L=project_ang({(0,0,0,0,0,0,0,i,j,k):one})
                T={(0,a,e):w for (a,e),w in beam_angular(i,j,k)}
                for e in set(L)|set(T):
                    z=L.get(e,zero())-T.get(e,zero())
                    assert not any(z[t]for t in range(7)),(i,j,k,e,z)
    src=list(original.main_raw(cols=(0,),ids=(111,)))
    tab=angular([(idx,n,J,5,j,X,D,u)for idx,n,J,j,X,D,u in src])
    got=v_terms(project_ang(tab),0,0)
    ref=original.vtable(original.angular(src))
    # The two polynomial forms may differ by y*v + (1-y*v)=1.
    V=system(0)[0]
    A=reduce_v(got,V);B=reduce_v(ref,V)
    for k in set(A)|set(B):
        z=A.get(k,zero())-B.get(k,zero())
        assert not any(z[j]for j in range(7)),(k,z)
    print('old w moments, angular recurrence, N=0 id=111 all equal',len(A))
if __name__=='__main__':main()
