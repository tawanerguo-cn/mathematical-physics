from v16linked import *
def beta_data(a,z):
    H=mp.harmonic
    A=H(a-1)-H(a+2);B=H(2)-H(a+2)
    L=mp.log(z)+A;S=mp.log(z*(1-z))+2*A+4*B
    psi=lambda n:mp.zeta(2)-mp.fsum(1/mp.mpf(i)**2 for i in range(1,n))
    T=mp.psi(1,a+3);U=mp.psi(1,a);V=mp.psi(1,3)
    return mp.beta(a,3),L,S,L*L+U-T,L*S+2*U-6*T,S*S+4*U+16*V-36*T
def series(z,n):
    z=mp.mpf(str(z));out=[mp.zero]*3;H=H2=0;Z=mp.zeta(2)
    # coefficient at z^(j-1), include -M/(2 a t^2) shifted by one
    for j in range(n):
        i=j+1;w=mp.mpf(1)/i
        H+=w;H2+=w**2
        B,L,S,LL,LS,SS=beta_data(j+2,z)
        a=i;m=i*(1-H);mm=i*((1-H)**2+1-H2)
        li=i*(H2-w*w)-H+w
        term=[a,a*(L-1+S)-3*m,a*(mp.mpf('2.5')-Z+LL/2-L+LS-S+SS/2)-li+(-3*L+3-3*S)*m+4*mm+H/2+L*i*j/4]
        for k in range(3):out[k]+=B*z**(j-1)*term[k]
    P=mp.taylor(lambda b:pref(1+b)/(2+2*b),0,2)
    return [mp.fsum(out[i]*P[j-i]for i in range(j+1))for j in range(3)]
def check(z):
    mp.dps=31
    a=analytic(z);b=series(z,max(24,int(-56/mp.log(z))))
    print(z,[float(x-y)for x,y in zip(a,b)],flush=True)
    return max(abs(x-y)for x,y in zip(a,b))
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(3) as pool:assert max(pool.map(check,[.01,.05,.1,.25,.5,.75,.9,.95,.99]))<1e-19
